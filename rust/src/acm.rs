//! Arnold cat map shuffling (step 3) and its reverse, ported from the Numba
//! kernels `fast_acm_shuffle` and `fast_acm_reverse_shuffle`.
//!
//! The image is covered by `alpha` overlapping N x N squares (N = min side).
//! In each square, every pixel (a, b) of the first N-1 rows and columns is
//! swapped with the cat-map target ((2a + b) % N, (a + b) % N), k times.
//! Like the Python code, targets are not offset by the square's origin, and
//! the reverse visits the squares in the same order as the forward.
//!
//! Instead of performing k x (N-1)^2 swaps per channel, the swaps are turned
//! into one permutation (k passes by repeated squaring), computed once per
//! image size and applied to each channel as a parallel gather.

use numpy::ndarray::{Array2, ArrayView2};
use rayon::prelude::*;

/// Python's `is_prime` (6k ± 1 trial division).
fn is_prime(n: usize) -> bool {
    if n <= 1 {
        return false;
    }
    if n <= 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut i = 5;
    while i * i <= n {
        if n.is_multiple_of(i) || n.is_multiple_of(i + 2) {
            return false;
        }
        i += 6;
    }
    true
}

/// Python's `largest_prime_before`: the largest prime below `limit`, if any.
fn largest_prime_before(limit: usize) -> Option<usize> {
    (2..limit).rev().find(|&n| is_prime(n))
}

/// Shuffle geometry derived from the image size, as in `applyACM_numba`.
#[derive(Debug, PartialEq)]
struct Geometry {
    side: usize,
    k: usize,
    origins: Vec<(usize, usize)>,
}

fn geometry(m: usize, n: usize) -> Result<Geometry, String> {
    let side = m.min(n);
    if side < 2 {
        return Err("ACM needs at least 2 rows and 2 columns".into());
    }
    let long = m.max(n);
    let alpha = long.div_ceil(side);
    let extra = side - long % side;
    let eta = if alpha > 1 {
        extra / (alpha - 1)
    } else {
        extra / alpha
    } as i64;
    let k = largest_prime_before(side / 2)
        .ok_or_else(|| format!("no prime below {} for an image side of {side}", side / 2))?;

    let (side_i, m_i, n_i) = (side as i64, m as i64, n as i64);
    let (mut x0, mut y0) = (0i64, 0i64);
    let mut origins = Vec::with_capacity(alpha);
    for i in 0..alpha {
        // every swap touches rows x0..x0+side-1 and columns y0..y0+side-1
        if x0 < 0 || y0 < 0 || x0 + side_i - 1 > m_i || y0 + side_i - 1 > n_i {
            return Err(format!(
                "square {i} at ({x0}, {y0}) falls outside the image"
            ));
        }
        origins.push((x0 as usize, y0 as usize));
        if i == alpha - 1 {
            if m > n {
                x0 = m_i - side_i;
            } else {
                y0 = n_i - side_i;
            }
        } else if m > n {
            x0 += side_i - eta;
        } else {
            y0 = x0 + side_i - eta; // uses x0, as in the Python code
        }
    }
    Ok(Geometry { side, k, origins })
}

/// Gather: out[pos] = data[perm[pos]], in parallel.
fn gather<T: Copy + Send + Sync>(data: &[T], perm: &[u32]) -> Vec<T> {
    perm.par_iter().map(|&p| data[p as usize]).collect()
}

/// The permutation one pass of swaps over a square applies: after the pass,
/// position `pos` holds the value that was at `pass[pos]`.
fn one_pass(m: usize, n: usize, side: usize, origin: (usize, usize), reverse: bool) -> Vec<u32> {
    let mut pass: Vec<u32> = (0..(m * n) as u32).collect();
    let (x0, y0) = origin;
    for step_a in 0..side - 1 {
        let a = if reverse { side - 2 - step_a } else { step_a };
        for step_b in 0..side - 1 {
            let b = if reverse { side - 2 - step_b } else { step_b };
            let target = ((2 * a + b) % side) * n + (a + b) % side;
            pass.swap((x0 + a) * n + (y0 + b), target);
        }
    }
    pass
}

/// `pass` applied `k` times, by repeated squaring: O(log k) parallel gathers.
fn power(pass: Vec<u32>, mut k: usize) -> Vec<u32> {
    let mut result: Vec<u32> = (0..pass.len() as u32).collect();
    let mut base = pass;
    while k > 0 {
        if k & 1 == 1 {
            result = gather(&result, &base);
        }
        k >>= 1;
        if k > 0 {
            base = gather(&base, &base);
        }
    }
    result
}

/// The whole ACM step for an m x n image as one gather permutation.
///
/// Every swap moves positions, never inspects values, so k passes over each
/// square compose into a single permutation that depends only on the size.
/// Squares are applied in the Python order for both directions.
pub fn permutation(m: usize, n: usize, reverse: bool) -> Result<Vec<u32>, String> {
    let Geometry { side, k, origins } = geometry(m, n)?;
    if m * n > u32::MAX as usize {
        return Err("image too large for ACM".into());
    }
    let mut total: Vec<u32> = (0..(m * n) as u32).collect();
    for origin in origins {
        let square = power(one_pass(m, n, side, origin, reverse), k);
        total = gather(&total, &square);
    }
    Ok(total)
}

/// Apply a permutation from `permutation` to one plane.
pub fn apply_permutation(image: ArrayView2<u8>, perm: &[u32]) -> Result<Array2<u8>, String> {
    if image.len() != perm.len() {
        return Err("permutation does not match the image size".into());
    }
    let image = image.as_standard_layout();
    let pixels = image.as_slice().expect("standard layout is contiguous");
    Array2::from_shape_vec(image.dim(), gather(pixels, perm)).map_err(|e| e.to_string())
}

/// ACM over three same-shaped planes, sharing one permutation.
pub fn acm_planes(planes: [ArrayView2<u8>; 3], reverse: bool) -> Result<[Array2<u8>; 3], String> {
    let (m, n) = planes[0].dim();
    if planes.iter().any(|p| p.dim() != (m, n)) {
        return Err("channels must have the same shape".into());
    }
    let perm = permutation(m, n, reverse)?;
    let [r, g, b] = planes.map(|p| apply_permutation(p, &perm));
    Ok([r?, g?, b?])
}

/// Step 3: Arnold cat map shuffle of one plane (`applyACM_numba`).
#[cfg(test)]
fn acm_plane(image: ArrayView2<u8>) -> Result<Array2<u8>, String> {
    let (m, n) = image.dim();
    apply_permutation(image, &permutation(m, n, false)?)
}

/// Reverse of step 3 (`applyRevACM_numba`): replays the swaps backwards.
#[cfg(test)]
fn rev_acm_plane(image: ArrayView2<u8>) -> Result<Array2<u8>, String> {
    let (m, n) = image.dim();
    apply_permutation(image, &permutation(m, n, true)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The original swap loop, kept to prove the permutation gives the same result.
    fn reference_shuffle(image: ArrayView2<u8>, reverse: bool) -> Array2<u8> {
        let (m, n) = image.dim();
        let Geometry { side, k, origins } = geometry(m, n).unwrap();
        let mut out = image.as_standard_layout().into_owned();
        let px = out.as_slice_mut().unwrap();
        for (x0, y0) in origins {
            for _ in 0..k {
                for step_a in 0..side - 1 {
                    let a = if reverse { side - 2 - step_a } else { step_a };
                    for step_b in 0..side - 1 {
                        let b = if reverse { side - 2 - step_b } else { step_b };
                        let target = ((2 * a + b) % side) * n + (a + b) % side;
                        px.swap((x0 + a) * n + (y0 + b), target);
                    }
                }
            }
        }
        out
    }

    #[test]
    fn permutation_matches_swap_loop_on_many_shapes() {
        for (m, n) in [
            (8, 8),
            (16, 16),
            (16, 24),
            (24, 16),
            (12, 40),
            (40, 12),
            (64, 64),
            (30, 31),
        ] {
            let image = Array2::from_shape_fn((m, n), |(i, j)| ((i * 131 + j * 17) % 256) as u8);
            if geometry(m, n).is_err() {
                assert!(
                    acm_plane(image.view()).is_err(),
                    "{m}x{n} should be rejected"
                );
                continue;
            }
            for reverse in [false, true] {
                let fast = if reverse {
                    rev_acm_plane(image.view())
                } else {
                    acm_plane(image.view())
                };
                assert_eq!(
                    fast.unwrap(),
                    reference_shuffle(image.view(), reverse),
                    "{m}x{n} reverse={reverse}"
                );
            }
        }
    }

    #[test]
    fn primes_match_python_helpers() {
        assert_eq!(largest_prime_before(128), Some(127));
        assert_eq!(largest_prime_before(512), Some(509));
        assert_eq!(largest_prime_before(3), Some(2));
        assert_eq!(largest_prime_before(2), None);
        assert!(!is_prime(1) && is_prime(2) && is_prime(97) && !is_prime(91));
    }

    #[test]
    fn square_geometry_is_one_square_at_origin() {
        let g = geometry(256, 256).unwrap();
        assert_eq!((g.side, g.k, g.origins), (256, 127, vec![(0, 0)]));
    }

    #[test]
    fn reverse_undoes_forward_on_square_images() {
        let image = Array2::from_shape_fn((16, 16), |(i, j)| (i * 16 + j) as u8);
        let shuffled = acm_plane(image.view()).unwrap();
        assert_ne!(shuffled, image);
        assert_eq!(rev_acm_plane(shuffled.view()).unwrap(), image);
    }

    #[test]
    fn tiny_images_are_rejected() {
        assert!(acm_plane(Array2::<u8>::zeros((4, 4)).view()).is_err()); // no prime below 2
        assert!(acm_plane(Array2::<u8>::zeros((1, 8)).view()).is_err());
    }
}
