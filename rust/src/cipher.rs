//! Whole-image encryption and decryption built from the ported steps.
//!
//! Inter-channel mixing is the only step that couples the channels; every
//! later step (mix rows, ACM, spiral, DNA) runs on each channel on its own.
//! Key-derived inputs (IV, rule maps, DSM) still come from Python. With
//! `parallel`, the per-channel work runs on three threads via rayon.

use numpy::ndarray::{Array2, ArrayView2};
use rayon::prelude::*;

use crate::acm::{apply_permutation, permutation};
use crate::dna;
use crate::mixing::{inter_mix_planes, mix_rows_plane, rev_inter_mix_planes, rev_mix_rows_plane};
use crate::spiral::{rev_spiral_mixing_plane, spiral_mixing_plane};

/// Key-derived inputs, as produced by `build_params` in Python.
pub struct Keys<'a> {
    pub iv: &'a [u8],
    pub rm1: ArrayView2<'a, u8>,
    pub rm3: ArrayView2<'a, u8>,
    pub rm4: ArrayView2<'a, u8>,
    pub dsm: &'a [u8],
}

/// Three planes in r, g, b order.
pub type Rgb = [Array2<u8>; 3];

/// Signature shared by `encrypt` and `decrypt`.
pub type CipherFn =
    fn(ArrayView2<u8>, ArrayView2<u8>, ArrayView2<u8>, &Keys, bool) -> Result<Rgb, String>;

/// Apply a per-channel step to all three planes, on three threads if `parallel`.
fn each_channel(
    planes: Rgb,
    parallel: bool,
    step: impl Fn(Array2<u8>) -> Result<Array2<u8>, String> + Sync,
) -> Result<Rgb, String> {
    let out: Vec<Array2<u8>> = if parallel {
        planes
            .into_par_iter()
            .map(&step)
            .collect::<Result<_, _>>()?
    } else {
        planes.into_iter().map(&step).collect::<Result<_, _>>()?
    };
    out.try_into()
        .map_err(|_| "expected three channels".to_string())
}

/// Reshape one value per pixel back into an (h, w) plane.
fn to_plane(values: numpy::ndarray::Array1<u8>, h: usize, w: usize) -> Result<Array2<u8>, String> {
    values
        .into_shape_with_order((h, w))
        .map_err(|e| e.to_string())
}

/// Encrypt the r, g, b planes: steps 1 to 7 of the cipher.
pub fn encrypt(
    r: ArrayView2<u8>,
    g: ArrayView2<u8>,
    b: ArrayView2<u8>,
    keys: &Keys,
    parallel: bool,
) -> Result<Rgb, String> {
    let (h, w) = r.dim();
    if g.dim() != (h, w) || b.dim() != (h, w) {
        return Err("channels must have the same shape".into());
    }
    if keys.iv.len() < h {
        return Err("iv needs one value per row".into());
    }
    let acm = permutation(h, w, false)?; // depends only on the size; shared by all channels
    let (rd, gd, bd) = inter_mix_planes(r, g, b);
    each_channel([rd, gd, bd], parallel, |plane| {
        let plane = mix_rows_plane(plane.view(), keys.iv);
        let plane = apply_permutation(plane.view(), &acm)?;
        let plane = spiral_mixing_plane(plane.view())?;
        let bases = dna::encode(plane.view(), keys.rm1)?;
        let bases = dna::substitute(bases.view(), keys.dsm, keys.rm3)?;
        to_plane(dna::decode(bases.view(), keys.rm4)?, h, w)
    })
}

/// Decrypt the r, g, b planes of a cipher image: the steps in reverse.
pub fn decrypt(
    r: ArrayView2<u8>,
    g: ArrayView2<u8>,
    b: ArrayView2<u8>,
    keys: &Keys,
    parallel: bool,
) -> Result<Rgb, String> {
    let (h, w) = r.dim();
    if g.dim() != (h, w) || b.dim() != (h, w) {
        return Err("channels must have the same shape".into());
    }
    if keys.iv.len() < h {
        return Err("iv needs one value per row".into());
    }
    let acm = permutation(h, w, true)?;
    let [rd, gd, bd] = each_channel(
        [r.to_owned(), g.to_owned(), b.to_owned()],
        parallel,
        |plane| {
            let bases = dna::encode(plane.view(), keys.rm4)?;
            let bases = dna::rev_substitute(bases.view(), keys.dsm, keys.rm3)?;
            let plane = to_plane(dna::decode(bases.view(), keys.rm1)?, h, w)?;
            let plane = rev_spiral_mixing_plane(plane.view())?;
            let plane = apply_permutation(plane.view(), &acm)?;
            Ok(rev_mix_rows_plane(plane.view(), keys.iv))
        },
    )?;
    let (r, g, b) = rev_inter_mix_planes(rd.view(), gd.view(), bd.view());
    Ok([r, g, b])
}

#[cfg(test)]
mod tests {
    use super::*;
    use numpy::ndarray::Array2;

    struct OwnedKeys {
        iv: Vec<u8>,
        rm1: Array2<u8>,
        rm3: Array2<u8>,
        rm4: Array2<u8>,
        dsm: Vec<u8>,
    }

    impl OwnedKeys {
        fn new(h: usize, w: usize) -> Self {
            let pixels = h * w;
            let rm = |seed: usize| {
                Array2::from_shape_fn((pixels, 4), |(p, k)| ((p * 7 + k * 3 + seed) % 8 + 1) as u8)
            };
            Self {
                iv: (0..h).map(|i| (i * 37 % 256) as u8).collect(),
                rm1: rm(1),
                rm3: rm(2),
                rm4: rm(3),
                dsm: (0..pixels * 4).map(|i| (i * 5 % 4) as u8).collect(),
            }
        }

        fn keys(&self) -> Keys<'_> {
            Keys {
                iv: &self.iv,
                rm1: self.rm1.view(),
                rm3: self.rm3.view(),
                rm4: self.rm4.view(),
                dsm: &self.dsm,
            }
        }
    }

    #[test]
    fn decrypt_undoes_encrypt_on_square_images() {
        let (h, w) = (16, 16);
        let owned = OwnedKeys::new(h, w);
        let keys = owned.keys();
        let plane =
            |s: usize| Array2::from_shape_fn((h, w), |(i, j)| ((i * w + j) * s % 256) as u8);
        let (r, g, b) = (plane(1), plane(3), plane(7));
        let [cr, cg, cb] = encrypt(r.view(), g.view(), b.view(), &keys, false).unwrap();
        assert_ne!(cr, r);
        let parallel = encrypt(r.view(), g.view(), b.view(), &keys, true).unwrap();
        assert_eq!(parallel, [cr.clone(), cg.clone(), cb.clone()]);
        let back = decrypt(cr.view(), cg.view(), cb.view(), &keys, true).unwrap();
        assert_eq!(back, [r, g, b]);
    }

    #[test]
    fn short_iv_is_rejected() {
        let owned = OwnedKeys::new(16, 16);
        let keys = Keys {
            iv: &[1, 2],
            ..owned.keys()
        };
        let plane = Array2::<u8>::zeros((16, 16));
        assert!(encrypt(plane.view(), plane.view(), plane.view(), &keys, true).is_err());
    }
}
