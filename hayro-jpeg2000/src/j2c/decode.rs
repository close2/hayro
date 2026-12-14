//! Decoding JPEG2000 code streams.
//!
//! This is the "core" module of the crate that orchestrates all
//! stages in such a way that a given codestream is decoded into its
//! component channels.

use alloc::boxed::Box;
use alloc::vec::Vec;

use super::bitplane::{BitPlaneDecodeBuffers, BitPlaneDecodeContext, Magnitude, Narrow, Wide};
use super::build::{CodeBlock, Decomposition, Layer, Precinct, Segment, SubBand, SubBandType};
use super::codestream::{
    ComponentInfo, Header, ProgressionOrder, QuantizationStyle, WaveletTransform,
};
use super::idwt::IDWTOutput;
use super::progression::{
    IteratorInput, ProgressionData, component_position_resolution_layer_progression,
    layer_resolution_component_position_progression,
    position_component_resolution_layer_progression,
    resolution_layer_component_position_progression,
    resolution_position_component_layer_progression,
};
use super::tag_tree::TagNode;
use super::tile::{ComponentTile, ResolutionTile, Tile};
use super::{ComponentData, bitplane, build, exact, idwt, mct, segment, tile};
use crate::error::{DecodingError, Result, TileError, ValidationError, bail};
use crate::j2c::segment::MAX_BITPLANE_COUNT;
use crate::math::SimdBuffer;
use crate::reader::BitReader;
use core::ops::Range;

pub(crate) fn decode<'a>(
    data: &'a [u8],
    header: &'a Header<'a>,
    ctx: &mut DecoderContext<'a>,
) -> Result<()> {
    let mut reader = BitReader::new(data);
    let tiles = tile::parse(&mut reader, header)?;

    if tiles.is_empty() {
        bail!(TileError::Invalid);
    }

    ctx.reset(header, &tiles[0])?;

    for tile in &tiles {
        trace!(
            "tile {} rect [{},{} {}x{}]",
            tile.idx,
            tile.rect.x0,
            tile.rect.y0,
            tile.rect.width(),
            tile.rect.height(),
        );

        let iter_input = IteratorInput::new(tile);

        let progression_iterator: Box<dyn Iterator<Item = ProgressionData>> =
            match tile.progression_order {
                ProgressionOrder::LayerResolutionComponentPosition => {
                    Box::new(layer_resolution_component_position_progression(iter_input))
                }
                ProgressionOrder::ResolutionLayerComponentPosition => {
                    Box::new(resolution_layer_component_position_progression(iter_input))
                }
                ProgressionOrder::ResolutionPositionComponentLayer => Box::new(
                    resolution_position_component_layer_progression(iter_input)
                        .ok_or(DecodingError::InvalidProgressionIterator)?,
                ),
                ProgressionOrder::PositionComponentResolutionLayer => Box::new(
                    position_component_resolution_layer_progression(iter_input)
                        .ok_or(DecodingError::InvalidProgressionIterator)?,
                ),
                ProgressionOrder::ComponentPositionResolutionLayer => Box::new(
                    component_position_resolution_layer_progression(iter_input)
                        .ok_or(DecodingError::InvalidProgressionIterator)?,
                ),
            };

        decode_tile(
            tile,
            header,
            progression_iterator,
            &mut ctx.tile_decode_context,
            &mut ctx.channel_data,
            &mut ctx.exact_channels,
            &mut ctx.real_channels,
            &mut ctx.storage,
        )?;
    }

    // Note that this assumes that either all tiles have MCT or none of them.
    // In theory, only some could have it... But hopefully no such cursed
    // images exist!
    if ctx.exact {
        if tiles[0].mct {
            if tiles[0].component_infos[0].wavelet_transform() == WaveletTransform::Irreversible97 {
                exact::inverse_ict(&mut ctx.real_channels, header)?;
            } else {
                exact::inverse_rct(&mut ctx.exact_channels, header)?;
            }
        }
        exact::apply_sign_shift(&mut ctx.exact_channels, &header.component_infos);
        exact::settle_real(
            &mut ctx.exact_channels,
            &ctx.real_channels,
            &header.component_infos,
        );
        return Ok(());
    }

    if tiles[0].mct {
        mct::apply_inverse(&mut ctx.channel_data, &tiles[0].component_infos, header)?;
    }

    apply_sign_shift(&mut ctx.channel_data, &header.component_infos);

    Ok(())
}

/// A decoder context for decoding JPEG2000 images.
#[derive(Default)]
pub struct DecoderContext<'a> {
    tile_decode_context: TileDecodeContext,
    /// The raw, decoded samples for each channel.
    pub(crate) channel_data: Vec<ComponentData>,
    /// Whether the decode is exact: every component reversible, and its
    /// samples carried as integers in [`Self::exact_channels`] rather than as
    /// floats in [`Self::channel_data`].
    pub(crate) exact: bool,
    /// The samples of each channel of an exact decode.
    pub(crate) exact_channels: Vec<Vec<i64>>,
    /// Whether an exact decode also reconstructs a 9-7 component, in `f64`
    /// (`Image::decode_reconstructed`).
    pub(crate) real: bool,
    /// The real-valued samples of each 9-7 channel of such a decode, before
    /// they are rounded into [`Self::exact_channels`]; empty for a reversible
    /// channel, and empty altogether unless [`Self::real`] is set.
    pub(crate) real_channels: Vec<Vec<f64>>,
    storage: DecompositionStorage<'a>,
}

impl DecoderContext<'_> {
    fn reset(&mut self, header: &Header<'_>, initial_tile: &Tile<'_>) -> Result<()> {
        self.tile_decode_context.reset();
        self.storage.reset();

        self.channel_data.clear();
        self.exact_channels.clear();
        self.real_channels.clear();
        let sample_count = (header.size_data.image_width() as usize)
            .checked_mul(header.size_data.image_height() as usize)
            .ok_or(ValidationError::ImageTooLarge)?;
        // TODO: SIMD Buffers should be reused across runs!
        for info in &initial_tile.component_infos {
            // An exact decode keeps its samples in `exact_channels`, so its
            // float buffers stay empty.
            let float_count = if self.exact { 0 } else { sample_count };
            self.channel_data.push(ComponentData {
                container: SimdBuffer::zeros(float_count),
                bit_depth: info.size_info.precision,
            });
            if self.exact {
                self.exact_channels.push(alloc::vec![0; sample_count]);
            }
            if self.exact && self.real {
                let irreversible = info.wavelet_transform() == WaveletTransform::Irreversible97;
                self.real_channels
                    .push(alloc::vec![0.0; if irreversible { sample_count } else { 0 }]);
            }
        }

        Ok(())
    }
}

fn decode_tile<'a, 'b>(
    tile: &'b Tile<'a>,
    header: &Header<'_>,
    progression_iterator: Box<dyn Iterator<Item = ProgressionData> + '_>,
    tile_ctx: &mut TileDecodeContext,
    channel_data: &mut [ComponentData],
    exact_channels: &mut [Vec<i64>],
    real_channels: &mut [Vec<f64>],
    storage: &mut DecompositionStorage<'a>,
) -> Result<()> {
    storage.reset();

    // This is the method that orchestrates all steps.

    // First, we build the decompositions, including their sub-bands, precincts
    // and code blocks.
    build::build(tile, storage, header.skipped_resolution_levels)?;
    // Next, we parse the layers/segments for each code block.
    segment::parse(tile, progression_iterator, header, storage)?;

    // Interleave bitplane decoding, IDWT, and storage for each component tile
    // so we can reuse the coefficient and IDWT buffers.
    let exact = !exact_channels.is_empty();
    // Whether a decode is exact, and whether it reconstructs a 9-7
    // component, is read from these stores being non-empty, so a context
    // reused for another kind of decode empties them.
    storage.exact_coefficients.clear();
    if exact {
        storage
            .exact_coefficients
            .resize(storage.coefficients.len(), 0);
    }
    storage.real_coefficients.clear();
    if !real_channels.is_empty() {
        storage
            .real_coefficients
            .resize(storage.coefficients.len(), 0.0);
    }

    for (idx, component_info) in header.component_infos.iter().enumerate() {
        if idx > 0 {
            let count = storage.tile_decompositions[idx].coefficient_count;
            storage.coefficients[..count].fill(0.0);
            let exact_count = count.min(storage.exact_coefficients.len());
            storage.exact_coefficients[..exact_count].fill(0);
            let real_count = count.min(storage.real_coefficients.len());
            storage.real_coefficients[..real_count].fill(0.0);
        }
        // We then decode the bitplanes of each code block, yielding the
        // (possibly dequantized) coefficients of each code block.
        decode_component_tile_bit_planes(idx, tile, tile_ctx, storage, header)?;
        if exact && component_info.wavelet_transform() == WaveletTransform::Irreversible97 {
            // F.3.8.2's real-valued lifting and the same placement, in `f64`.
            let (samples, rect) = exact::idwt(
                storage,
                &storage.real_coefficients,
                idx,
                header,
                exact::filter_97i,
            );
            store_samples(
                tile,
                header,
                component_info,
                &samples,
                rect,
                &mut real_channels[idx],
            );
            continue;
        }
        if exact {
            // Annex F's integer lifting and the same placement, in `i64`.
            let (samples, rect) = exact::idwt(
                storage,
                &storage.exact_coefficients,
                idx,
                header,
                exact::filter_53r,
            );
            store_samples(
                tile,
                header,
                component_info,
                &samples,
                rect,
                &mut exact_channels[idx],
            );
            continue;
        }
        // Next, we apply the inverse discrete wavelet transform.
        idwt::apply(
            storage,
            tile_ctx,
            idx,
            header,
            component_info.wavelet_transform(),
        );
        // Finally, we store the raw samples for the tile area in the correct
        // location. Note that in case we have MCT, we are not applying it yet.
        // It will be applied in the very end once all tiles have been processed.
        // The reason we do this is that applying MCT requires access to the
        // data from _all_ components. If we didn't defer this until the end
        // we would have to collect the IDWT outputs of all components before
        // applying it. By not applying MCT here, we can get away with doing
        // IDWT and store on a per-component basis. Thus, we only need to
        // store one IDWT output at a time, allowing for better reuse of
        // allocations.
        store(
            tile,
            header,
            tile_ctx,
            &mut channel_data[idx],
            component_info,
        );
    }

    Ok(())
}

/// All decompositions for a single tile.
#[derive(Clone)]
pub(crate) struct TileDecompositions {
    pub(crate) first_ll_sub_band: usize,
    pub(crate) decompositions: Range<usize>,
    pub(crate) coefficient_count: usize,
}

impl TileDecompositions {
    pub(crate) fn sub_band_iter(
        &self,
        resolution: u8,
        decompositions: &[Decomposition],
    ) -> SubBandIter {
        let indices = if resolution == 0 {
            [
                self.first_ll_sub_band,
                self.first_ll_sub_band,
                self.first_ll_sub_band,
            ]
        } else {
            decompositions[self.decompositions.clone()][resolution as usize - 1].sub_bands
        };

        SubBandIter {
            next_idx: 0,
            indices,
            resolution,
        }
    }
}

#[derive(Clone)]
pub(crate) struct SubBandIter {
    resolution: u8,
    next_idx: usize,
    indices: [usize; 3],
}

impl Iterator for SubBandIter {
    type Item = usize;

    fn next(&mut self) -> Option<Self::Item> {
        let value = if self.resolution == 0 {
            if self.next_idx > 0 {
                None
            } else {
                Some(self.indices[0])
            }
        } else if self.next_idx >= self.indices.len() {
            None
        } else {
            Some(self.indices[self.next_idx])
        };

        self.next_idx += 1;

        value
    }
}

/// A buffer so that we can reuse allocations for layers/code blocks/etc.
/// across different tiles.
#[derive(Default)]
pub(crate) struct DecompositionStorage<'a> {
    pub(crate) segments: Vec<Segment<'a>>,
    pub(crate) layers: Vec<Layer>,
    pub(crate) code_blocks: Vec<CodeBlock>,
    pub(crate) precincts: Vec<Precinct>,
    pub(crate) tag_tree_nodes: Vec<TagNode>,
    pub(crate) coefficients: Vec<f32>,
    /// The coefficients of an exact decode, indexed as [`Self::coefficients`].
    pub(crate) exact_coefficients: Vec<i64>,
    /// The dequantised coefficients of a 9-7 component in an exact decode
    /// that reconstructs one, indexed as [`Self::coefficients`].
    pub(crate) real_coefficients: Vec<f64>,
    pub(crate) sub_bands: Vec<SubBand>,
    pub(crate) decompositions: Vec<Decomposition>,
    pub(crate) tile_decompositions: Vec<TileDecompositions>,
}

impl DecompositionStorage<'_> {
    fn reset(&mut self) {
        self.segments.clear();
        self.layers.clear();
        self.code_blocks.clear();
        // No need to clear the coefficients, as they will be resized
        // and then overridden.
        // self.coefficients.clear();
        self.precincts.clear();
        self.sub_bands.clear();
        self.decompositions.clear();
        self.tile_decompositions.clear();
        self.tag_tree_nodes.clear();
    }
}

/// A reusable context used during the decoding of a single tile.
///
/// Some of the fields are temporary in nature and reset after moving on to the
/// next tile, some contain global state.
#[derive(Default)]
pub(crate) struct TileDecodeContext {
    /// A reusable buffer for the IDWT output.
    pub(crate) idwt_output: IDWTOutput,
    /// A scratch buffer used during IDWT.
    pub(crate) idwt_scratch_buffer: Vec<f32>,
    /// A reusable context for decoding code blocks.
    pub(crate) bit_plane_decode_context: BitPlaneDecodeContext<Narrow>,
    /// The same for a sub-band whose bit-planes are more than [`Narrow`] holds.
    pub(crate) wide_bit_plane_decode_context: BitPlaneDecodeContext<Wide>,
    /// Reusable buffers for decoding bitplanes.
    pub(crate) bit_plane_decode_buffers: BitPlaneDecodeBuffers,
}

impl TileDecodeContext {
    fn reset(&mut self) {
        // This method doesn't do anything, just keeping it there in case
        // it's needed in the future.
        // Bitplane decode context and buffers will be reset in the
        // corresponding methods. IDWT output and scratch buffer will be
        // overridden on demand, so those don't need to be reset either.
    }
}

fn decode_component_tile_bit_planes<'a>(
    component_idx: usize,
    tile: &Tile<'a>,
    tile_ctx: &mut TileDecodeContext,
    storage: &mut DecompositionStorage<'a>,
    header: &Header<'_>,
) -> Result<()> {
    let component_info = &tile.component_infos[component_idx];

    // Only decode the resolution levels we actually care about.
    for resolution in 0..component_info.num_resolution_levels() - header.skipped_resolution_levels {
        let tile_composition = &storage.tile_decompositions[component_idx];
        let sub_band_iter = tile_composition.sub_band_iter(resolution, &storage.decompositions);

        for sub_band_idx in sub_band_iter {
            decode_sub_band_bitplanes(
                sub_band_idx,
                resolution,
                component_info,
                tile_ctx,
                storage,
                header,
            )?;
        }
    }

    Ok(())
}

fn decode_sub_band_bitplanes(
    sub_band_idx: usize,
    resolution: u8,
    component_info: &ComponentInfo,
    tile_ctx: &mut TileDecodeContext,
    storage: &mut DecompositionStorage<'_>,
    header: &Header<'_>,
) -> Result<()> {
    let sub_band = &storage.sub_bands[sub_band_idx];

    let quantised =
        component_info.quantization_info.quantization_style != QuantizationStyle::NoQuantization;
    let irreversible = component_info.wavelet_transform() == WaveletTransform::Irreversible97;
    let exact = !storage.exact_coefficients.is_empty();
    let real = exact && irreversible && !storage.real_coefficients.is_empty();
    if exact && !real && (quantised || irreversible) {
        bail!(DecodingError::NotReversible);
    }
    let dequantization_step = {
        if !quantised {
            1.0
        } else {
            let (exponent, mantissa) =
                component_info.exponent_mantissa(sub_band.sub_band_type, resolution)?;

            let r_b = {
                let log_gain = match sub_band.sub_band_type {
                    SubBandType::LowLow => 0,
                    SubBandType::LowHigh => 1,
                    SubBandType::HighLow => 1,
                    SubBandType::HighHigh => 2,
                };

                component_info.size_info.precision as u16 + log_gain
            };

            crate::math::pow2i(r_b as i32 - exponent as i32) * (1.0 + (mantissa as f32) / 2048.0)
        }
    };
    // Formula E-3's step again in `f64` for a 9-7 component reconstructed
    // there: `2^(Rb - εb)` is a power of two and `1 + μb / 2^11` has twelve
    // significant bits, so the step is exact, and so is its product with a
    // coefficient of at most 38 significant bits.
    let real_step = if !real || !quantised {
        1.0
    } else {
        let (exponent, mantissa) =
            component_info.exponent_mantissa(sub_band.sub_band_type, resolution)?;
        let log_gain = match sub_band.sub_band_type {
            SubBandType::LowLow => 0,
            SubBandType::LowHigh | SubBandType::HighLow => 1,
            SubBandType::HighHigh => 2,
        };
        let r_b = i32::from(component_info.size_info.precision) + log_gain;
        crate::math::pow2i_f64(r_b - i32::from(exponent)) * (1.0 + f64::from(mantissa) / 2048.0)
    };

    let num_bitplanes = {
        let (exponent, _) = component_info.exponent_mantissa(sub_band.sub_band_type, resolution)?;
        // Equation (E-2)
        let num_bitplanes = (component_info.quantization_info.guard_bits as u16)
            .checked_add(exponent)
            .and_then(|x| x.checked_sub(1))
            .ok_or(DecodingError::InvalidBitplaneCount)?;

        if num_bitplanes > MAX_BITPLANE_COUNT as u16 {
            bail!(DecodingError::TooManyBitplanes);
        }

        num_bitplanes as u8
    };

    for precinct in sub_band
        .precincts
        .clone()
        .map(|idx| &storage.precincts[idx])
    {
        for code_block in precinct
            .code_blocks
            .clone()
            .map(|idx| &storage.code_blocks[idx])
        {
            // Turn the signs and magnitudes into singular coefficients and
            // copy them into the sub-band.
            let x_offset = code_block.rect.x0 - sub_band.rect.x0;
            let y_offset = code_block.rect.y0 - sub_band.rect.y0;
            let stride = sub_band.rect.width() as usize;
            let base_idx = y_offset as usize * stride + x_offset as usize;

            if u32::from(num_bitplanes) <= Narrow::BITS {
                bitplane::decode(
                    code_block,
                    sub_band.sub_band_type,
                    num_bitplanes,
                    &component_info.coding_style.parameters.code_block_style,
                    &mut tile_ctx.bit_plane_decode_context,
                    &mut tile_ctx.bit_plane_decode_buffers,
                    storage,
                    header.strict,
                )?;
                store_code_block(
                    &tile_ctx.bit_plane_decode_context,
                    base_idx,
                    stride,
                    &mut storage.coefficients[sub_band.coefficients.clone()],
                    CodeBlockStore {
                        exact: storage
                            .exact_coefficients
                            .get_mut(sub_band.coefficients.clone())
                            .filter(|_| !real)
                            .unwrap_or_default(),
                        real: storage
                            .real_coefficients
                            .get_mut(sub_band.coefficients.clone())
                            .filter(|_| real)
                            .unwrap_or_default(),
                        real_step,
                    },
                    irreversible,
                    dequantization_step,
                );
            } else {
                bitplane::decode(
                    code_block,
                    sub_band.sub_band_type,
                    num_bitplanes,
                    &component_info.coding_style.parameters.code_block_style,
                    &mut tile_ctx.wide_bit_plane_decode_context,
                    &mut tile_ctx.bit_plane_decode_buffers,
                    storage,
                    header.strict,
                )?;
                store_code_block(
                    &tile_ctx.wide_bit_plane_decode_context,
                    base_idx,
                    stride,
                    &mut storage.coefficients[sub_band.coefficients.clone()],
                    CodeBlockStore {
                        exact: storage
                            .exact_coefficients
                            .get_mut(sub_band.coefficients.clone())
                            .filter(|_| !real)
                            .unwrap_or_default(),
                        real: storage
                            .real_coefficients
                            .get_mut(sub_band.coefficients.clone())
                            .filter(|_| real)
                            .unwrap_or_default(),
                        real_step,
                    },
                    irreversible,
                    dequantization_step,
                );
            }
        }
    }

    Ok(())
}

/// Where an exact decode keeps one sub-band's coefficients: as integers for
/// a reversible component, or as `f64`s times `real_step` for a 9-7 one. At
/// most one of the two is non-empty, and neither in a drawing decode.
struct CodeBlockStore<'s> {
    exact: &'s mut [i64],
    real: &'s mut [f64],
    real_step: f64,
}

/// Copy a decoded code-block's coefficients into its sub-band, from
/// `base_idx` with `stride` samples a row: as integers where the decode is
/// exact, as `f64`s times the step where it reconstructs a 9-7 component,
/// otherwise as floats times the dequantisation step.
fn store_code_block<M: Magnitude>(
    context: &BitPlaneDecodeContext<M>,
    mut base_idx: usize,
    stride: usize,
    float_store: &mut [f32],
    store: CodeBlockStore<'_>,
    irreversible: bool,
    dequantization_step: f32,
) {
    let CodeBlockStore {
        exact: exact_store,
        real: real_store,
        real_step,
    } = store;
    for (coefficients, coefficient_states) in context.coefficient_rows() {
        if !real_store.is_empty() {
            let out_row = &mut real_store[base_idx..];
            for ((output, coefficient), coefficient_state) in
                out_row.iter_mut().zip(coefficients).zip(coefficient_states)
            {
                *output = coefficient.reconstructed_real(coefficient_state) * real_step;
            }
        } else if exact_store.is_empty() {
            let out_row = &mut float_store[base_idx..];
            for ((output, coefficient), coefficient_state) in
                out_row.iter_mut().zip(coefficients).zip(coefficient_states)
            {
                *output = coefficient.reconstructed(coefficient_state, irreversible);
                *output *= dequantization_step;
            }
        } else {
            let out_row = &mut exact_store[base_idx..];
            for ((output, coefficient), coefficient_state) in
                out_row.iter_mut().zip(coefficients).zip(coefficient_states)
            {
                *output = coefficient.reconstructed_exact(coefficient_state);
            }
        }
        base_idx += stride;
    }
}

fn apply_sign_shift(channel_data: &mut [ComponentData], component_infos: &[ComponentInfo]) {
    use crate::math::{Level, dispatch, f32x8};

    for (channel, component_info) in channel_data.iter_mut().zip(component_infos.iter()) {
        let offset = crate::math::pow2i(i32::from(component_info.size_info.precision) - 1);
        dispatch!(Level::new(), simd => {
            let offset_v = f32x8::splat(simd, offset);
            for chunk in channel.container.chunks_exact_mut(8) {
                let v = f32x8::from_slice(simd, chunk);
                (v + offset_v).store(chunk);
            }
        });
    }
}

fn store<'a>(
    tile: &'a Tile<'a>,
    header: &Header<'_>,
    tile_ctx: &mut TileDecodeContext,
    channel_data: &mut ComponentData,
    component_info: &ComponentInfo,
) {
    let idwt_output = &tile_ctx.idwt_output;
    store_samples(
        tile,
        header,
        component_info,
        &idwt_output.coefficients,
        idwt_output.rect,
        &mut channel_data.container,
    );
}

/// Copy a component tile's reconstructed samples, `input` covering
/// `input_rect`, to their place in the component's `output`, the same for a
/// float decode and an exact one.
fn store_samples<T: Copy>(
    tile: &Tile<'_>,
    header: &Header<'_>,
    component_info: &ComponentInfo,
    input: &[T],
    input_rect: super::rect::IntRect,
    output: &mut [T],
) {
    let component_tile = ComponentTile::new(tile, component_info);
    let resolution_tile = ResolutionTile::new(
        component_tile,
        component_info.num_resolution_levels() - 1 - header.skipped_resolution_levels,
    );

    let (scale_x, scale_y) = (
        component_info.size_info.horizontal_resolution,
        component_info.size_info.vertical_resolution,
    );

    let (image_x_offset, image_y_offset) = (
        header.size_data.image_area_x_offset,
        header.size_data.image_area_y_offset,
    );

    if scale_x == 1 && scale_y == 1 {
        // If no sub-sampling, use a fast path where we copy rows of coefficients
        // at once.

        // The rect of the IDWT output corresponds to the rect of the highest
        // decomposition level of the tile, which is usually not 1:1 aligned
        // with the actual tile rectangle. We also need to account for the
        // offset of the reference grid.

        let skip_x = image_x_offset.saturating_sub(input_rect.x0);
        let skip_y = image_y_offset.saturating_sub(input_rect.y0);

        let input_row_iter = input
            .chunks_exact(input_rect.width() as usize)
            .skip(skip_y as usize)
            .take(input_rect.height() as usize);

        let output_row_iter = output
            .chunks_exact_mut(header.size_data.image_width() as usize)
            .skip(resolution_tile.rect.y0.saturating_sub(image_y_offset) as usize);

        for (input_row, output_row) in input_row_iter.zip(output_row_iter) {
            let input_row = &input_row[skip_x as usize..];
            let output_row = &mut output_row
                [resolution_tile.rect.x0.saturating_sub(image_x_offset) as usize..]
                [..input_row.len()];

            output_row.copy_from_slice(input_row);
        }
    } else {
        let image_width = header.size_data.image_width();
        let image_height = header.size_data.image_height();

        let x_shrink_factor = header.size_data.x_shrink_factor;
        let y_shrink_factor = header.size_data.y_shrink_factor;

        let x_offset = header
            .size_data
            .image_area_x_offset
            .div_ceil(x_shrink_factor);
        let y_offset = header
            .size_data
            .image_area_y_offset
            .div_ceil(y_shrink_factor);

        // Otherwise, copy sample by sample.
        for y in resolution_tile.rect.y0..resolution_tile.rect.y1 {
            let relative_y = (y - component_tile.rect.y0) as usize;
            let reference_grid_y = (scale_y as u32 * y) / y_shrink_factor;

            for x in resolution_tile.rect.x0..resolution_tile.rect.x1 {
                let relative_x = (x - component_tile.rect.x0) as usize;
                let reference_grid_x = (scale_x as u32 * x) / x_shrink_factor;

                let sample = input[relative_y * input_rect.width() as usize + relative_x];

                for x_position in u32::max(reference_grid_x, x_offset)
                    ..u32::min(reference_grid_x + scale_x as u32, image_width + x_offset)
                {
                    for y_position in u32::max(reference_grid_y, y_offset)
                        ..u32::min(reference_grid_y + scale_y as u32, image_height + y_offset)
                    {
                        let pos = (y_position - y_offset) as usize * image_width as usize
                            + (x_position - x_offset) as usize;

                        output[pos] = sample;
                    }
                }
            }
        }
    }
}
