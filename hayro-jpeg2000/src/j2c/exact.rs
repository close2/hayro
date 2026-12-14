//! An exact decode: the reversible path of ISO/IEC 15444-1 carried in integers.
//!
//! Annex F's 5-3 reversible filter (F.3.8.1), Annex G's reversible component
//! transformation (G.2) and G.1.2's DC level shift are defined on integers, and
//! for a component with no quantisation (E.1.1) Formulas E-6 to E-8 make the
//! reconstructed coefficients integers too. The float path carries every
//! sample in an `f32`, whose integers are exact to 2^24 only; a component may
//! be 38 bits deep (Table A.11), and a coefficient a few bits deeper still. So
//! the exact path carries them in `i64` instead, and computes each step on the
//! integers the standard defines it on. It is scalar and allocates per level:
//! it exists for readers that need the codestream's integers rather than for
//! drawing, which stays on the float path.
//!
//! The irreversible path has no integers to carry. Formula E-6 reconstructs a
//! 9-7 coefficient as `(q + r 2^(Mb - Nb)) Δb`, "where r is a reconstruction
//! parameter, which can be arbitrarily chosen by the decoder" (E.1.1.2),
//! F.3.8.2's lifting is real-valued with "no rounding operation", and G.3's
//! transformation is real-valued too, so no decode states such a component's
//! samples exactly. What a reader of a deep one needs instead is a
//! reconstruction whose own arithmetic adds less than a sample's unit to the
//! one E-6 defines, which `f32` cannot give past 2^24. So the same structure
//! carries a 9-7 component in `f64`, with `r` one half as the float path
//! chooses it, and rounds each sample to the nearest integer at the end.

use alloc::vec;
use alloc::vec::Vec;

use super::build::Decomposition;
use super::codestream::{ComponentInfo, Header};
use super::decode::DecompositionStorage;
use super::rect::IntRect;
use crate::error::{ColorError, Result, bail, err};

/// The inverse wavelet transform of one component tile, in integers under
/// the 5-3 filter or in `f64` under the 9-7: the `2D_SR` procedure (F.3.2)
/// applied once per decomposition level, from the lowest resolution up, over
/// the coefficients in `store` with `filter` as `1D_FILTR`. Returns the
/// samples and the rectangle they cover.
pub(crate) fn idwt<T: Copy + Default>(
    storage: &DecompositionStorage<'_>,
    store: &[T],
    component_idx: usize,
    header: &Header<'_>,
    filter: fn(&mut [T], u32),
) -> (Vec<T>, IntRect) {
    let tile_decompositions = &storage.tile_decompositions[component_idx];
    let decompositions = &storage.decompositions[tile_decompositions.decompositions.clone()];
    let decompositions = &decompositions[..decompositions
        .len()
        .saturating_sub(header.skipped_resolution_levels as usize)];
    let ll_sub_band = &storage.sub_bands[tile_decompositions.first_ll_sub_band];

    let mut samples = store[ll_sub_band.coefficients.clone()].to_vec();
    let mut rect = ll_sub_band.rect;
    for decomposition in decompositions {
        samples = interleave(&samples, rect, decomposition, storage, store);
        rect = decomposition.rect;
        if rect.width() > 0 && rect.height() > 0 {
            horizontal(&mut samples, rect, filter);
            vertical(&mut samples, rect, filter);
        }
    }

    (samples, rect)
}

/// The `2D_INTERLEAVE` procedure (F.3.3): the four sub-bands of one level
/// placed on its grid, a sample at an even column and row from LL, odd column
/// and even row from HL, even column and odd row from LH, both odd from HH.
/// Each band's rectangle is in its own coordinates (B.5), so the sample at
/// `(u, v)` is the band's `(u / 2, v / 2)`.
fn interleave<T: Copy + Default>(
    ll: &[T],
    ll_rect: IntRect,
    decomposition: &Decomposition,
    storage: &DecompositionStorage<'_>,
    store: &[T],
) -> Vec<T> {
    let rect = decomposition.rect;
    let width = rect.width() as usize;
    let mut output = vec![T::default(); width * rect.height() as usize];
    let band = |idx: usize| {
        let sub_band = &storage.sub_bands[decomposition.sub_bands[idx]];
        (&store[sub_band.coefficients.clone()], sub_band.rect)
    };
    let bands = [(ll, ll_rect), band(0), band(1), band(2)];

    for v in rect.y0..rect.y1 {
        for u in rect.x0..rect.x1 {
            let (samples, band_rect) = bands[(u % 2 + 2 * (v % 2)) as usize];
            let x = (u / 2 - band_rect.x0) as usize;
            let y = (v / 2 - band_rect.y0) as usize;
            output[(v - rect.y0) as usize * width + (u - rect.x0) as usize] =
                samples[y * band_rect.width() as usize + x];
        }
    }

    output
}

/// The `HOR_SR` procedure (F.3.4): every row through `1D_SR`.
fn horizontal<T>(samples: &mut [T], rect: IntRect, filter: fn(&mut [T], u32)) {
    let width = rect.width() as usize;
    for row in samples.chunks_exact_mut(width) {
        filter(row, rect.x0);
    }
}

/// The `VER_SR` procedure (F.3.5): every column through `1D_SR`.
fn vertical<T: Copy + Default>(samples: &mut [T], rect: IntRect, filter: fn(&mut [T], u32)) {
    let width = rect.width() as usize;
    let mut column = vec![T::default(); rect.height() as usize];
    for x in 0..width {
        for (y, value) in column.iter_mut().enumerate() {
            *value = samples[y * width + x];
        }
        filter(&mut column, rect.y0);
        for (y, value) in column.iter().enumerate() {
            samples[y * width + x] = *value;
        }
    }
}

/// The `1D_SR` procedure (F.3.6) under the 5-3 reversible filter (F.3.8.1),
/// with `1D_EXTR`'s periodic symmetric extension (F.3.7), on a signal whose
/// first sample has the absolute index `i0`.
pub(crate) fn filter_53r(signal: &mut [i64], i0: u32) {
    let n = signal.len();
    let first_even = (i0 % 2) as usize;

    // F.3.6: a signal of one sample is itself where its index is even, and
    // half of itself where it is odd.
    if n == 1 {
        if first_even == 1 {
            signal[0] = signal[0].div_euclid(2);
        }
        return;
    }

    // F.3.7: one sample of extension on either side is all the 5-3 filter
    // reads, mirrored about the first and the last sample.
    let at = |signal: &[i64], index: isize| -> i64 {
        let index = if index < 0 {
            -index
        } else if index as usize >= n {
            2 * (n as isize - 1) - index
        } else {
            index
        };
        signal[index as usize]
    };

    // Formula F-5, at every even absolute index.
    for p in (first_even..n).step_by(2) {
        let p = p as isize;
        let sum = at(signal, p - 1) + at(signal, p + 1) + 2;
        signal[p as usize] -= sum.div_euclid(4);
    }
    // Formula F-6, at every odd absolute index, from the even samples just made.
    for p in (1 - first_even..n).step_by(2) {
        let p = p as isize;
        let sum = at(signal, p - 1) + at(signal, p + 1);
        signal[p as usize] += sum.div_euclid(2);
    }
}

/// The `1D_SR` procedure (F.3.6) under the 9-7 irreversible filter
/// (F.3.8.2, Formula F-7) in `f64`, on a signal whose first sample has the
/// absolute index `i0`, extended by `1D_EXTR`'s periodic symmetric extension
/// (F.3.7, Formula F-4).
pub(crate) fn filter_97i(signal: &mut [f64], i0: u32) {
    // Table F-4, to the fifteen decimals the table prints.
    const ALPHA: f64 = -1.586_134_342_059_924;
    const BETA: f64 = -0.052_980_118_572_961;
    const GAMMA: f64 = 0.882_911_075_530_934;
    const DELTA: f64 = 0.443_506_852_043_971;
    const K: f64 = 1.230_174_104_914_001;
    // Table F-2 and F-3: the 9-7 filter reads at most four samples of
    // extension on either side.
    const EXTENSION: usize = 4;

    let n = signal.len();
    let first_even = (i0 % 2) as usize;

    // F.3.6: a signal of one sample is itself where its index is even, and
    // half of itself where it is odd.
    if n == 1 {
        if first_even == 1 {
            signal[0] /= 2.0;
        }
        return;
    }

    // Formula F-4: the index a sample `offset` places from the first stands
    // at, reflected about the first and the last sample with period
    // `2 (n - 1)`.
    let period = 2 * (n - 1);
    let mut extended = vec![0.0; n + 2 * EXTENSION];
    for (offset, value) in extended.iter_mut().enumerate() {
        let index = (offset as isize - EXTENSION as isize).rem_euclid(period as isize) as usize;
        let index = if index >= n { period - index } else { index };
        *value = signal[index];
    }

    // An extended position is even where its absolute index is.
    let even_from = (first_even + EXTENSION) % 2;
    let odd_from = 1 - even_from;
    let len = extended.len();
    // A lifting step updates every position of one parity that has a
    // neighbour on both sides; the outermost extension samples go stale, and
    // four steps carry that no further than the extension reaches.
    let step = |extended: &mut [f64], from: usize, factor: f64| {
        let first = if from == 0 { 2 } else { from };
        for p in (first..len - 1).step_by(2) {
            extended[p] -= factor * (extended[p - 1] + extended[p + 1]);
        }
    };

    // Steps 1 and 2: even samples times K, odd ones divided by it.
    for (p, value) in extended.iter_mut().enumerate() {
        if p % 2 == even_from {
            *value *= K;
        } else {
            *value /= K;
        }
    }
    // Steps 3 to 6, each from the samples the step before made.
    step(&mut extended, even_from, DELTA);
    step(&mut extended, odd_from, GAMMA);
    step(&mut extended, even_from, BETA);
    step(&mut extended, odd_from, ALPHA);

    signal.copy_from_slice(&extended[EXTENSION..EXTENSION + n]);
}

/// The inverse irreversible component transformation, Formula G-7, on the
/// first three components, in `f64`.
pub(crate) fn inverse_ict(channels: &mut [Vec<f64>], header: &Header<'_>) -> Result<()> {
    if channels.len() < 3 {
        return if header.strict {
            err!(ColorError::Mct)
        } else {
            Ok(())
        };
    }

    let [y0, y1, y2, ..] = channels else {
        bail!(ColorError::Mct);
    };
    // G.3: the transformation "shall be used only with the 9-7 irreversible
    // filter", so each of the three is a 9-7 channel of the same size.
    if y0.is_empty() || y0.len() != y1.len() || y1.len() != y2.len() {
        bail!(ColorError::Mct);
    }

    for ((y0, y1), y2) in y0.iter_mut().zip(y1.iter_mut()).zip(y2.iter_mut()) {
        let i0 = *y0 + 1.402 * *y2;
        let i1 = *y0 - 0.344_13 * *y1 - 0.714_14 * *y2;
        let i2 = *y0 + 1.772 * *y1;
        *y0 = i0;
        *y1 = i1;
        *y2 = i2;
    }

    Ok(())
}

/// Each 9-7 channel's real samples, G.1.2's shift added as the float path adds
/// it, rounded to the nearest integer and held to the component's range: the
/// standard rounds nowhere on this path and clips nowhere, and a sample is an
/// integer of `Ssiz` bits (A.5.1), so the reconstruction is brought to the
/// nearest one there is.
pub(crate) fn settle_real(
    channels: &mut [Vec<i64>],
    real_channels: &[Vec<f64>],
    component_infos: &[ComponentInfo],
) {
    for ((channel, real), component_info) in
        channels.iter_mut().zip(real_channels).zip(component_infos)
    {
        if real.is_empty() {
            continue;
        }
        let precision = component_info.size_info.precision;
        let offset = crate::math::pow2i_f64(i32::from(precision) - 1);
        // At most 2^38 - 1 (Table A.11), which an `f64` holds exactly.
        let max = ((1_u64 << precision) - 1) as f64;
        for (sample, value) in channel.iter_mut().zip(real) {
            let shifted = (*value + offset + 0.5).clamp(0.0, max);
            // Below 2^38 and not negative, so the cast truncates to the floor.
            *sample = shifted as i64;
        }
    }
}

/// The inverse reversible component transformation, Formula G-6, on the
/// first three components.
pub(crate) fn inverse_rct(channels: &mut [Vec<i64>], header: &Header<'_>) -> Result<()> {
    if channels.len() < 3 {
        return if header.strict {
            err!(ColorError::Mct)
        } else {
            Ok(())
        };
    }

    let [y0, y1, y2, ..] = channels else {
        bail!(ColorError::Mct);
    };
    if y0.len() != y1.len() || y1.len() != y2.len() {
        bail!(ColorError::Mct);
    }

    for ((y0, y1), y2) in y0.iter_mut().zip(y1.iter_mut()).zip(y2.iter_mut()) {
        let i1 = *y0 - (*y2 + *y1).div_euclid(4);
        let i0 = *y2 + i1;
        let i2 = *y1 + i1;
        *y0 = i0;
        *y1 = i1;
        *y2 = i2;
    }

    Ok(())
}

/// G.1.2's inverse DC level shift, `2^(Ssiz - 1)` added back, applied as the
/// float path applies it.
pub(crate) fn apply_sign_shift(channels: &mut [Vec<i64>], component_infos: &[ComponentInfo]) {
    for (channel, component_info) in channels.iter_mut().zip(component_infos) {
        let offset = 1_i64 << (component_info.size_info.precision - 1);
        for sample in channel {
            *sample += offset;
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::{DecodeSettings, DecoderContext, Image};

    /// Each fixture is a 70 × 67 single-component reversible codestream and the
    /// samples it was written from, as little-endian `u64`s. 70 × 67 crosses a
    /// 64 × 64 code-block both ways; the samples hold both extremes the depth
    /// can code, the midpoint either side and a pseudo-random fill.
    fn round_trip(codestream: &[u8], samples: &[u8], depth: u8) {
        let expected: alloc::vec::Vec<i64> = samples
            .chunks_exact(8)
            .map(|chunk| i64::from_le_bytes(chunk.try_into().unwrap()))
            .collect();
        let image = Image::new(codestream, &DecodeSettings::default()).unwrap();
        let mut context = DecoderContext::default();
        let components = image.decode_exact(&mut context).unwrap();
        assert_eq!(components.len(), 1);
        assert_eq!(components[0].bit_depth(), depth);
        assert_eq!(components[0].samples(), &expected[..], "depth {depth}");
    }

    #[test]
    fn a_25_bit_component_is_read_exactly() {
        round_trip(
            include_bytes!("../../tests/exact/deep-25.j2c"),
            include_bytes!("../../tests/exact/deep-25.samples"),
            25,
        );
    }

    #[test]
    fn a_31_bit_component_is_read_exactly() {
        round_trip(
            include_bytes!("../../tests/exact/deep-31.j2c"),
            include_bytes!("../../tests/exact/deep-31.samples"),
            31,
        );
    }

    #[test]
    fn a_32_bit_component_is_read_exactly() {
        round_trip(
            include_bytes!("../../tests/exact/deep-32.j2c"),
            include_bytes!("../../tests/exact/deep-32.samples"),
            32,
        );
    }

    #[test]
    fn a_37_bit_component_is_read_exactly() {
        round_trip(
            include_bytes!("../../tests/exact/deep-37.j2c"),
            include_bytes!("../../tests/exact/deep-37.samples"),
            37,
        );
    }

    #[test]
    fn a_38_bit_component_is_read_exactly() {
        round_trip(
            include_bytes!("../../tests/exact/deep-38.j2c"),
            include_bytes!("../../tests/exact/deep-38.samples"),
            38,
        );
    }

    /// An eight-bit RGB codestream written by another encoder under the
    /// reversible component transformation, with decomposition levels, read
    /// back as the planes it was written from (`.u8`, plane by plane).
    fn reversible_rgb(codestream: &[u8], planes: &[u8]) {
        let image = Image::new(codestream, &DecodeSettings::default()).unwrap();
        let mut context = DecoderContext::default();
        let components = image.decode_exact(&mut context).unwrap();
        let decoded: alloc::vec::Vec<i64> = components
            .iter()
            .flat_map(|component| component.samples().iter().copied())
            .collect();
        let expected: alloc::vec::Vec<i64> = planes.iter().map(|&value| i64::from(value)).collect();
        assert_eq!(decoded, expected);
    }

    #[test]
    fn tiles_and_one_level_under_the_rct_are_read_exactly() {
        reversible_rgb(
            include_bytes!("../../tests/exact/rct-g038.j2k"),
            include_bytes!("../../tests/exact/rct-g038.u8"),
        );
    }

    #[test]
    fn five_levels_under_the_rct_are_read_exactly() {
        reversible_rgb(
            include_bytes!("../../tests/exact/rct-g029.j2k"),
            include_bytes!("../../tests/exact/rct-g029.u8"),
        );
    }

    /// The float path still reads a deep component, approximately: what it
    /// draws is unchanged in kind, and it no longer refuses past 31 bits.
    #[test]
    fn the_float_path_reads_a_38_bit_component_approximately() {
        let codestream = include_bytes!("../../tests/exact/deep-38.j2c");
        let image = Image::new(codestream, &DecodeSettings::default()).unwrap();
        let mut context = DecoderContext::default();
        let decoded = image.decode(&mut context).unwrap();
        let first = decoded.components()[0].samples()[0];
        assert!((first - crate::math::pow2i(38)).abs() <= crate::math::pow2i(38 - 23));
    }

    /// F.3.6 and F.3.8.1 on a hand-worked signal: the inverse of the forward
    /// 5-3 lifting (F.4.8.1) of `[5, 7, 1, 2, 9]` starting at an even index.
    #[test]
    fn the_5_3_filter_inverts_the_forward_lifting() {
        let x = [5_i64, 7, 1, 2, 9];
        // Forward, F-9 then F-10, with the same symmetric extension.
        let ext = |s: &[i64], i: isize| -> i64 {
            let n = s.len() as isize;
            let i = if i < 0 {
                -i
            } else if i >= n {
                2 * (n - 1) - i
            } else {
                i
            };
            s[i as usize]
        };
        let mut y = x;
        for p in (1..5).step_by(2) {
            y[p] = x[p] - (ext(&x, p as isize - 1) + ext(&x, p as isize + 1)).div_euclid(2);
        }
        let odd = y;
        for p in (0..5).step_by(2) {
            y[p] = x[p] + (ext(&odd, p as isize - 1) + ext(&odd, p as isize + 1) + 2).div_euclid(4);
        }
        let mut signal = y;
        super::filter_53r(&mut signal, 0);
        assert_eq!(signal, x);

        let mut odd_start = [8_i64];
        super::filter_53r(&mut odd_start, 3);
        assert_eq!(odd_start, [4]);
    }

    /// A 9-7 component of `depth` bits with no decomposition level, whose
    /// coefficients are the samples of `deep-<depth>.j2c` less `2^(depth-1)`:
    /// the same codestream with COD's transformation byte set to the 9-7
    /// filter and QCD restated as scalar expounded quantisation with the same
    /// guard bits and exponent and a mantissa of 1024, so E-2 decodes the same
    /// bit-planes and E-3 makes the step `2^(Rb - εb) * 3 / 2`.
    ///
    /// With no level there is no wavelet, so a sample is Formula E-6 with `r`
    /// one half, G.1.2's shift added, rounded to the nearest integer and held
    /// to the depth's range, computed here in integers over a denominator of
    /// four: `(2 |q| + 1) * 3 * 2^(Rb - εb)` is four times the reconstruction.
    fn reconstructed_without_levels(codestream: &[u8], samples: &[u8], depth: u8, exponent: u8) {
        let expected = formula_e_6(samples, depth, exponent);
        let image = Image::new(codestream, &DecodeSettings::default()).unwrap();
        let mut context = DecoderContext::default();
        let components = image.decode_reconstructed(&mut context).unwrap();
        assert_eq!(components.len(), 1);
        assert!(components[0].is_reconstructed());
        assert_eq!(components[0].bit_depth(), depth);
        assert_eq!(components[0].samples(), &expected[..], "depth {depth}");
    }

    /// The samples [`reconstructed_without_levels`] expects.
    fn formula_e_6(samples: &[u8], depth: u8, exponent: u8) -> Vec<i64> {
        let mid = 1_i128 << (depth - 1);
        let max = (1_i128 << depth) - 1;
        samples
            .as_chunks::<8>()
            .0
            .iter()
            .map(|chunk| {
                let q = i128::from(i64::from_le_bytes(*chunk)) - mid;
                let quadruple = if q == 0 {
                    0
                } else {
                    q.signum() * (2 * q.abs() + 1) * 3 * (1_i128 << (depth - exponent))
                };
                let rounded = (quadruple + 4 * mid + 2).div_euclid(4);
                i64::try_from(rounded.clamp(0, max)).unwrap()
            })
            .collect()
    }

    /// Why the reconstruction is not left to the float path: at 32 bits its
    /// `f32` misses Formula E-6 by more than a sample's unit.
    #[test]
    fn the_float_path_misses_a_32_bit_9_7_component_by_more_than_a_unit() {
        let expected = formula_e_6(include_bytes!("../../tests/exact/deep-32.samples"), 32, 31);
        let codestream = include_bytes!("../../tests/exact/deep97-32.j2c");
        let image = Image::new(codestream, &DecodeSettings::default()).unwrap();
        let mut context = DecoderContext::default();
        let decoded = image.decode(&mut context).unwrap();
        let worst = decoded.components()[0]
            .samples()
            .iter()
            .zip(&expected)
            .map(|(float, exact)| (f64::from(*float) - *exact as f64).abs())
            .fold(0.0, f64::max);
        assert!(worst > 1.0, "{worst}");
    }

    #[test]
    fn a_25_bit_9_7_component_is_reconstructed_by_formula_e_6() {
        reconstructed_without_levels(
            include_bytes!("../../tests/exact/deep97-25.j2c"),
            include_bytes!("../../tests/exact/deep-25.samples"),
            25,
            25,
        );
    }

    #[test]
    fn a_32_bit_9_7_component_is_reconstructed_by_formula_e_6() {
        reconstructed_without_levels(
            include_bytes!("../../tests/exact/deep97-32.j2c"),
            include_bytes!("../../tests/exact/deep-32.samples"),
            32,
            31,
        );
    }

    #[test]
    fn a_38_bit_9_7_component_is_reconstructed_by_formula_e_6() {
        reconstructed_without_levels(
            include_bytes!("../../tests/exact/deep97-38.j2c"),
            include_bytes!("../../tests/exact/deep-38.samples"),
            38,
            31,
        );
    }

    #[test]
    fn the_exact_decode_still_refuses_a_9_7_component() {
        let codestream = include_bytes!("../../tests/exact/deep97-32.j2c");
        let image = Image::new(codestream, &DecodeSettings::default()).unwrap();
        let mut context = DecoderContext::default();
        assert!(matches!(
            image.decode_exact(&mut context),
            Err(crate::DecodeError::Decoding(
                crate::error::DecodingError::NotReversible
            ))
        ));
        // The same context then reads a reversible codestream exactly.
        let reversible = include_bytes!("../../tests/exact/deep-32.j2c");
        let image = Image::new(reversible, &DecodeSettings::default()).unwrap();
        let components = image.decode_exact(&mut context).unwrap();
        assert!(!components[0].is_reconstructed());
    }

    /// Where `f32` carries a component well — eight and sixteen bits — the
    /// `f64` reconstruction and the float path differ by rounding alone. The
    /// codestreams are `OpenJPEG`'s: eight-bit RGB under G.3's transformation
    /// with five levels, and sixteen-bit grey in 32 × 32 tiles on an offset
    /// grid with three.
    fn agrees_with_the_float_path(codestream: &[u8]) {
        let image = Image::new(codestream, &DecodeSettings::default()).unwrap();
        let mut context = DecoderContext::default();
        let float = image.decode(&mut context).unwrap();
        let mut context = DecoderContext::default();
        let real = image.decode_reconstructed(&mut context).unwrap();
        assert_eq!(real.len(), float.components().len());
        for (real, float) in real.iter().zip(float.components()) {
            assert!(real.is_reconstructed());
            assert_eq!(real.samples().len(), float.samples().len());
            let max = ((1_i64 << real.bit_depth()) - 1) as f32;
            for (r, f) in real.samples().iter().zip(float.samples()) {
                let f = f.clamp(0.0, max);
                // f32 carries these samples to far better than a sixteenth.
                assert!((*r as f32 - f).abs() <= 0.5 + 1.0 / 16.0, "{r} against {f}");
            }
        }
    }

    #[test]
    fn an_eight_bit_rgb_ict_codestream_agrees_with_the_float_path() {
        agrees_with_the_float_path(include_bytes!("../../tests/exact/ict-97.j2k"));
    }

    #[test]
    fn a_sixteen_bit_tiled_codestream_agrees_with_the_float_path() {
        agrees_with_the_float_path(include_bytes!("../../tests/exact/gray97-16.j2k"));
    }

    /// F.3.8.2 inverts the analysis of F.4.8.2: the forward steps, run here
    /// as the inverse steps undone in reverse order over the same extension,
    /// then `filter_97i`, give back the signal, at every length to twelve and
    /// either parity of its first index.
    #[test]
    fn the_9_7_filter_inverts_the_forward_lifting() {
        const ALPHA: f64 = -1.586_134_342_059_924;
        const BETA: f64 = -0.052_980_118_572_961;
        const GAMMA: f64 = 0.882_911_075_530_934;
        const DELTA: f64 = 0.443_506_852_043_971;
        const K: f64 = 1.230_174_104_914_001;
        for n in 2..=12_usize {
            for i0 in [0_u32, 1, 6, 7] {
                let x: Vec<f64> = (0..n).map(|i| ((i * 37 + 11) % 23) as f64 - 9.5).collect();
                let period = 2 * (n - 1) as isize;
                let at = |s: &[f64], i: isize| {
                    let i = i.rem_euclid(period) as usize;
                    s[if i >= n { period as usize - i } else { i }]
                };
                let even = |p: usize| (p + i0 as usize).is_multiple_of(2);
                let mut y = x.clone();
                for (parity, factor) in
                    [(false, ALPHA), (true, BETA), (false, GAMMA), (true, DELTA)]
                {
                    let before = y.clone();
                    for p in 0..n {
                        if even(p) == parity {
                            let p = p as isize;
                            y[p as usize] += factor * (at(&before, p - 1) + at(&before, p + 1));
                        }
                    }
                }
                for (p, value) in y.iter_mut().enumerate() {
                    if even(p) {
                        *value /= K;
                    } else {
                        *value *= K;
                    }
                }
                super::filter_97i(&mut y, i0);
                for (a, b) in y.iter().zip(&x) {
                    assert!((a - b).abs() < 1e-9, "n {n} i0 {i0}: {a} against {b}");
                }
            }
        }
        let mut odd_start = [9.0_f64];
        super::filter_97i(&mut odd_start, 3);
        assert_eq!(odd_start, [4.5]);
    }
}
