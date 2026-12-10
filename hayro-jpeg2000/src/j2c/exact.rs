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

use alloc::vec;
use alloc::vec::Vec;

use super::build::Decomposition;
use super::codestream::{ComponentInfo, Header};
use super::decode::DecompositionStorage;
use super::rect::IntRect;
use crate::error::{ColorError, Result, bail, err};

/// The inverse wavelet transform of one component tile in integers: the
/// `2D_SR` procedure (F.3.2) applied once per decomposition level, from the
/// lowest resolution up. Returns the samples and the rectangle they cover.
pub(crate) fn idwt(
    storage: &DecompositionStorage<'_>,
    component_idx: usize,
    header: &Header<'_>,
) -> (Vec<i64>, IntRect) {
    let tile_decompositions = &storage.tile_decompositions[component_idx];
    let decompositions = &storage.decompositions[tile_decompositions.decompositions.clone()];
    let decompositions = &decompositions[..decompositions
        .len()
        .saturating_sub(header.skipped_resolution_levels as usize)];
    let ll_sub_band = &storage.sub_bands[tile_decompositions.first_ll_sub_band];

    let mut samples = storage.exact_coefficients[ll_sub_band.coefficients.clone()].to_vec();
    let mut rect = ll_sub_band.rect;
    for decomposition in decompositions {
        samples = interleave(&samples, rect, decomposition, storage);
        rect = decomposition.rect;
        if rect.width() > 0 && rect.height() > 0 {
            horizontal(&mut samples, rect);
            vertical(&mut samples, rect);
        }
    }

    (samples, rect)
}

/// The `2D_INTERLEAVE` procedure (F.3.3): the four sub-bands of one level
/// placed on its grid, a sample at an even column and row from LL, odd column
/// and even row from HL, even column and odd row from LH, both odd from HH.
/// Each band's rectangle is in its own coordinates (B.5), so the sample at
/// `(u, v)` is the band's `(u / 2, v / 2)`.
fn interleave(
    ll: &[i64],
    ll_rect: IntRect,
    decomposition: &Decomposition,
    storage: &DecompositionStorage<'_>,
) -> Vec<i64> {
    let rect = decomposition.rect;
    let width = rect.width() as usize;
    let mut output = vec![0; width * rect.height() as usize];
    let band = |idx: usize| {
        let sub_band = &storage.sub_bands[decomposition.sub_bands[idx]];
        (
            &storage.exact_coefficients[sub_band.coefficients.clone()],
            sub_band.rect,
        )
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
fn horizontal(samples: &mut [i64], rect: IntRect) {
    let width = rect.width() as usize;
    for row in samples.chunks_exact_mut(width) {
        filter_53r(row, rect.x0);
    }
}

/// The `VER_SR` procedure (F.3.5): every column through `1D_SR`.
fn vertical(samples: &mut [i64], rect: IntRect) {
    let width = rect.width() as usize;
    let mut column = vec![0; rect.height() as usize];
    for x in 0..width {
        for (y, value) in column.iter_mut().enumerate() {
            *value = samples[y * width + x];
        }
        filter_53r(&mut column, rect.y0);
        for (y, value) in column.iter().enumerate() {
            samples[y * width + x] = *value;
        }
    }
}

/// The `1D_SR` procedure (F.3.6) under the 5-3 reversible filter (F.3.8.1),
/// with `1D_EXTR`'s periodic symmetric extension (F.3.7), on a signal whose
/// first sample has the absolute index `i0`.
fn filter_53r(signal: &mut [i64], i0: u32) {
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
}
