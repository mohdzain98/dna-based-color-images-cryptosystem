//! Keyless diffusion steps: inter-channel mixing (step 1) and mix rows (step 2).

use numpy::ndarray::{Array2, ArrayView2};

use crate::operator::{op, operate};

/// Inter-channel mixing: each new channel mixes in the channels before it.
///
/// rd = r ⊗ (g ⊗ b), gd = g ⊗ (rd ⊗ b), bd = b ⊗ (rd ⊗ gd).
pub fn inter_mix_planes(
    r: ArrayView2<u8>,
    g: ArrayView2<u8>,
    b: ArrayView2<u8>,
) -> (Array2<u8>, Array2<u8>, Array2<u8>) {
    let rd = operate(r, operate(g, b).view());
    let gd = operate(g, operate(rd.view(), b).view());
    let bd = operate(b, operate(rd.view(), gd.view()).view());
    (rd, gd, bd)
}

/// Mix rows: each pixel is combined with the previous output in its row,
/// and the first pixel of row i with `iv[i]`.
pub fn mix_rows_plane(image: ArrayView2<u8>, iv: &[u8]) -> Array2<u8> {
    let mut out = image.to_owned();
    for (mut row, &seed) in out.rows_mut().into_iter().zip(iv) {
        let mut prev = seed;
        for pixel in row.iter_mut() {
            *pixel = op(*pixel, prev);
            prev = *pixel;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use numpy::ndarray::array;

    #[test]
    fn mix_rows_chains_from_the_iv() {
        let image = array![[1u8, 2], [3, 4]];
        let out = mix_rows_plane(image.view(), &[5, 6]);
        let first = op(1, 5);
        let second = op(3, 6);
        assert_eq!(out, array![[first, op(2, first)], [second, op(4, second)]]);
    }

    #[test]
    fn inter_mix_uses_updated_channels() {
        let (r, g, b) = (array![[10u8]], array![[20u8]], array![[30u8]]);
        let (rd, gd, bd) = inter_mix_planes(r.view(), g.view(), b.view());
        let rd0 = op(10, op(20, 30));
        let gd0 = op(20, op(rd0, 30));
        assert_eq!((rd[[0, 0]], gd[[0, 0]]), (rd0, gd0));
        assert_eq!(bd[[0, 0]], op(30, op(rd0, gd0)));
    }
}
