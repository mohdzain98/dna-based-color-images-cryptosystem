//! Spiral mixing (step 4) and its reverse, ported from
//! `Encryption.SpiralMixing` and `Decryption.rSpiralMixing`.
//!
//! The Python loops carry `i` and `j` between their four phases and allow
//! negative indices. For every size the Python code accepts, all accesses are
//! in range, so these ports index the pixel buffer directly with the same
//! operation order. The forward version needs an even number of rows and
//! columns: with an odd count, Python raises IndexError, and so do these
//! (via the binding). The literal, index-checked ports stay in the tests as a
//! reference.
//!
//! Each ⊗ depends on the value just written, so the loops are a long serial
//! chain. They run in the log domain (see `operator::LOG`), where ⊗ is a
//! one-cycle wrapping add, converting in and out once per plane.

use numpy::ndarray::{Array2, ArrayView2};

use crate::operator::{EXP, LOG};

/// p[t] = p[t] ⊗ p[s], in the log domain.
#[inline(always)]
fn mix(p: &mut [u8], t: usize, s: usize) {
    p[t] = p[t].wrapping_add(p[s]);
}

/// p[t] = rev_op(p[t], p[s]), in the log domain.
#[inline(always)]
fn unmix(p: &mut [u8], t: usize, s: usize) {
    p[t] = p[t].wrapping_sub(p[s]);
}

/// Copy a plane into the log domain as a row-major buffer.
fn to_log(mat: ArrayView2<u8>) -> Array2<u8> {
    mat.as_standard_layout().mapv(|x| LOG[usize::from(x)])
}

/// Convert a log-domain plane back to pixel values in place.
fn from_log(mut plane: Array2<u8>) -> Array2<u8> {
    plane.mapv_inplace(|k| EXP[usize::from(k)]);
    plane
}

/// Spiral mixing in four directions: forward row, forward column, backward
/// row, backward column. Errs where Python raises IndexError.
pub fn spiral_mixing_plane(mat: ArrayView2<u8>) -> Result<Array2<u8>, String> {
    let (rows, cols) = mat.dim();
    if rows < 2 || cols < 2 {
        return Err("spiral mixing needs at least 2 rows and 2 columns".into());
    }
    if rows % 2 == 1 || cols % 2 == 1 {
        return Err(format!(
            "spiral mixing needs an even number of rows and columns, got {rows}x{cols}"
        ));
    }
    let mut out = to_log(mat);
    let p = out.as_slice_mut().expect("row-major buffer");
    let at = |r: usize, c: usize| r * cols + c;
    let (mut i, mut j) = (0usize, 0usize);

    // forward spiral row
    for ii in 0..rows {
        i = ii;
        if i % 2 == 0 {
            if i != 0 {
                mix(p, at(i, 0), at(i - 1, 0));
            }
            for jj in 1..cols {
                j = jj;
                mix(p, at(i, j), at(i, j - 1));
            }
            mix(p, at(i + 1, j), at(i, j));
        } else {
            for jj in (0..cols - 1).rev() {
                j = jj;
                mix(p, at(i, j), at(i, j + 1));
            }
        }
    }

    // forward spiral column
    for jj in 0..cols {
        j = jj;
        if j % 2 == 0 {
            if j != 0 {
                mix(p, at(i, j), at(i, j - 1));
            }
            for ii in 1..rows {
                i = ii;
                mix(p, at(i, j), at(i - 1, j));
            }
            mix(p, at(i, j + 1), at(i, j));
        } else {
            for ii in (0..rows - 1).rev() {
                i = ii;
                mix(p, at(i, j), at(i + 1, j));
            }
        }
    }

    // backward spiral row
    for ii in (0..rows).rev() {
        i = ii;
        if i % 2 == 0 {
            for jj in 1..cols {
                j = jj;
                mix(p, at(i, j), at(i, j - 1));
            }
        } else {
            if i != rows - 1 {
                mix(p, at(i, j), at(i + 1, j));
            }
            for jj in (1..cols).rev() {
                j = jj;
                mix(p, at(i, j - 1), at(i, j));
            }
            mix(p, at(i - 1, j - 1), at(i, j - 1));
        }
    }

    // backward spiral column
    for jj in (0..cols).rev() {
        j = jj;
        if j % 2 == 0 {
            for ii in 1..rows {
                i = ii;
                mix(p, at(i, j), at(i - 1, j));
            }
        } else {
            if j != cols - 1 {
                mix(p, at(i, j), at(i, j + 1));
            }
            for ii in (1..rows).rev() {
                i = ii;
                mix(p, at(i - 1, j), at(i, j));
            }
            mix(p, at(i - 1, j - 1), at(i - 1, j));
        }
    }

    Ok(from_log(out))
}

/// Reverse spiral mixing: undoes the four phases in reverse order. Every
/// access is in range for any size of at least 2 x 2.
pub fn rev_spiral_mixing_plane(mat: ArrayView2<u8>) -> Result<Array2<u8>, String> {
    let (rows, cols) = mat.dim();
    if rows < 2 || cols < 2 {
        return Err("spiral mixing needs at least 2 rows and 2 columns".into());
    }
    let mut out = to_log(mat);
    let p = out.as_slice_mut().expect("row-major buffer");
    let at = |r: usize, c: usize| r * cols + c;

    // reverse backward spiral column
    for j in 0..cols {
        if j % 2 == 0 {
            for i in (1..rows).rev() {
                unmix(p, at(i, j), at(i - 1, j));
            }
            if j < cols - 1 {
                unmix(p, at(0, j), at(0, j + 1));
            }
        } else {
            for i in 0..rows - 1 {
                unmix(p, at(i, j), at(i + 1, j));
            }
            if j < cols - 1 {
                unmix(p, at(rows - 1, j), at(rows - 1, j + 1));
            }
        }
    }

    // reverse backward spiral row
    for i in 0..rows {
        if i % 2 == 0 {
            for j in (1..cols).rev() {
                unmix(p, at(i, j), at(i, j - 1));
            }
            if i < rows - 1 {
                unmix(p, at(i, 0), at(i + 1, 0));
            }
        } else {
            for j in 0..cols - 1 {
                unmix(p, at(i, j), at(i, j + 1));
            }
            if i < rows - 1 {
                unmix(p, at(i, cols - 1), at(i + 1, cols - 1));
            }
        }
    }

    // reverse forward spiral column
    for j in (0..cols).rev() {
        if j % 2 == 0 {
            for i in (1..rows).rev() {
                unmix(p, at(i, j), at(i - 1, j));
            }
            if j > 0 {
                unmix(p, at(0, j), at(0, j - 1));
            }
        } else {
            for i in 0..rows - 1 {
                unmix(p, at(i, j), at(i + 1, j));
            }
            if j > 0 {
                unmix(p, at(rows - 1, j), at(rows - 1, j - 1));
            }
        }
    }

    // reverse forward spiral row
    for i in (0..rows).rev() {
        if i % 2 == 0 {
            for j in (1..cols).rev() {
                unmix(p, at(i, j), at(i, j - 1));
            }
            if i != 0 {
                unmix(p, at(i, 0), at(i - 1, 0));
            }
        } else {
            for j in 0..cols - 1 {
                unmix(p, at(i, j), at(i, j + 1));
            }
            if i != 0 {
                unmix(p, at(i, cols - 1), at(i - 1, cols - 1));
            }
        }
    }

    Ok(from_log(out))
}

#[cfg(test)]
mod tests {
    use super::*;
    use numpy::ndarray::Array2;

    /// The literal, index-checked ports, kept to prove the fast versions equal.
    mod reference {
        use crate::operator::{op, rev_op};
        use numpy::ndarray::{Array2, ArrayView2};

        /// Python-style index: negative values count from the end, others must be in range.
        pub fn py_index(k: i64, len: usize) -> Result<usize, String> {
            let wrapped = if k < 0 { k + len as i64 } else { k };
            if (0..len as i64).contains(&wrapped) {
                Ok(wrapped as usize)
            } else {
                Err(format!("index {k} is out of bounds for size {len}"))
            }
        }

        /// m[target] = f(m[target], m[source]), with Python indexing rules.
        fn apply_at(
            f: fn(u8, u8) -> u8,
            m: &mut Array2<u8>,
            target: (i64, i64),
            source: (i64, i64),
        ) -> Result<(), String> {
            let (rows, cols) = m.dim();
            let t = (py_index(target.0, rows)?, py_index(target.1, cols)?);
            let s = (py_index(source.0, rows)?, py_index(source.1, cols)?);
            m[t] = f(m[t], m[s]);
            Ok(())
        }

        /// m[target] = m[target] ⊗ m[source].
        fn mix_at(
            m: &mut Array2<u8>,
            target: (i64, i64),
            source: (i64, i64),
        ) -> Result<(), String> {
            apply_at(op, m, target, source)
        }

        /// m[target] = rev_op(m[target], m[source]).
        fn unmix_at(
            m: &mut Array2<u8>,
            target: (i64, i64),
            source: (i64, i64),
        ) -> Result<(), String> {
            apply_at(rev_op, m, target, source)
        }

        /// Spiral mixing needs at least 2 rows and 2 columns, like the Python loops.
        fn check_size(rows: i64, cols: i64) -> Result<(), String> {
            if rows < 2 || cols < 2 {
                return Err("spiral mixing needs at least 2 rows and 2 columns".into());
            }
            Ok(())
        }

        /// Spiral mixing in four directions: forward row, forward column, backward
        /// row, backward column.
        ///
        /// A literal port of `Encryption.SpiralMixing`: like the Python loops, `i`
        /// and `j` keep their last value between phases and negative indices wrap.
        /// Returns Err where Python raises IndexError (e.g. an odd number of rows).
        pub fn reference_spiral(mat: ArrayView2<u8>) -> Result<Array2<u8>, String> {
            let mut m = mat.to_owned();
            let (rows, cols) = (m.nrows() as i64, m.ncols() as i64);
            check_size(rows, cols)?;
            let (mut i, mut j) = (0i64, 0i64);

            // forward spiral row
            for ii in 0..rows {
                i = ii;
                if i % 2 == 0 {
                    if i != 0 {
                        mix_at(&mut m, (i, 0), (i - 1, 0))?;
                    }
                    for jj in 1..cols {
                        j = jj;
                        mix_at(&mut m, (i, j), (i, j - 1))?;
                    }
                    mix_at(&mut m, (i + 1, j), (i, j))?;
                } else {
                    for jj in (0..cols - 1).rev() {
                        j = jj;
                        mix_at(&mut m, (i, j), (i, j + 1))?;
                    }
                }
            }

            // forward spiral column
            for jj in 0..cols {
                j = jj;
                if j % 2 == 0 {
                    if j != 0 {
                        mix_at(&mut m, (i, j), (i, j - 1))?;
                    }
                    for ii in 1..rows {
                        i = ii;
                        mix_at(&mut m, (i, j), (i - 1, j))?;
                    }
                    mix_at(&mut m, (i, j + 1), (i, j))?;
                } else {
                    for ii in (0..rows - 1).rev() {
                        i = ii;
                        mix_at(&mut m, (i, j), (i + 1, j))?;
                    }
                }
            }

            // backward spiral row
            for ii in (0..rows).rev() {
                i = ii;
                if i % 2 == 0 {
                    for jj in 1..cols {
                        j = jj;
                        mix_at(&mut m, (i, j), (i, j - 1))?;
                    }
                } else {
                    if i != rows - 1 {
                        mix_at(&mut m, (i, j), (i + 1, j))?;
                    }
                    for jj in (1..cols).rev() {
                        j = jj;
                        mix_at(&mut m, (i, j - 1), (i, j))?;
                    }
                    mix_at(&mut m, (i - 1, j - 1), (i, j - 1))?;
                }
            }

            // backward spiral column
            for jj in (0..cols).rev() {
                j = jj;
                if j % 2 == 0 {
                    for ii in 1..rows {
                        i = ii;
                        mix_at(&mut m, (i, j), (i - 1, j))?;
                    }
                } else {
                    if j != cols - 1 {
                        mix_at(&mut m, (i, j), (i, j + 1))?;
                    }
                    for ii in (1..rows).rev() {
                        i = ii;
                        mix_at(&mut m, (i - 1, j), (i, j))?;
                    }
                    mix_at(&mut m, (i - 1, j - 1), (i - 1, j))?;
                }
            }

            Ok(m)
        }

        /// Reverse spiral mixing: undoes the four phases of `spiral_mixing_plane`
        /// in reverse order.
        ///
        /// A literal port of `Decryption.rSpiralMixing`, with the same loop-variable
        /// and indexing rules as the forward port.
        pub fn reference_rev_spiral(mat: ArrayView2<u8>) -> Result<Array2<u8>, String> {
            let mut m = mat.to_owned();
            let (rows, cols) = (m.nrows() as i64, m.ncols() as i64);
            check_size(rows, cols)?;
            let (mut i, mut j);

            // reverse backward spiral column
            for jj in 0..cols {
                j = jj;
                if j % 2 == 0 {
                    i = rows - 1;
                    for ii in (1..rows).rev() {
                        i = ii;
                        unmix_at(&mut m, (i, j), (i - 1, j))?;
                    }
                    if j < cols - 1 {
                        unmix_at(&mut m, (i - 1, j), (i - 1, j + 1))?;
                    }
                } else {
                    i = 0;
                    for ii in 0..rows - 1 {
                        i = ii;
                        unmix_at(&mut m, (i, j), (i + 1, j))?;
                    }
                    if j < cols - 1 {
                        unmix_at(&mut m, (i + 1, j), (i + 1, j + 1))?;
                    }
                }
            }

            // reverse backward spiral row
            for ii in 0..rows {
                i = ii;
                if i % 2 == 0 {
                    j = cols - 1;
                    for jj in (1..cols).rev() {
                        j = jj;
                        unmix_at(&mut m, (i, j), (i, j - 1))?;
                    }
                    if i < rows - 1 {
                        unmix_at(&mut m, (i, j - 1), (i + 1, j - 1))?;
                    }
                } else {
                    j = 0;
                    for jj in 0..cols - 1 {
                        j = jj;
                        unmix_at(&mut m, (i, j), (i, j + 1))?;
                    }
                    if i < rows - 1 {
                        unmix_at(&mut m, (i, j + 1), (i + 1, j + 1))?;
                    }
                }
            }

            // reverse forward spiral column
            for jj in (0..cols).rev() {
                j = jj;
                if j % 2 == 0 {
                    i = rows - 1;
                    for ii in (1..rows).rev() {
                        i = ii;
                        unmix_at(&mut m, (i, j), (i - 1, j))?;
                    }
                    if j > 0 {
                        unmix_at(&mut m, (i - 1, j), (i - 1, j - 1))?;
                    }
                } else {
                    i = 0;
                    for ii in 0..rows - 1 {
                        i = ii;
                        unmix_at(&mut m, (i, j), (i + 1, j))?;
                    }
                    if j > 0 {
                        unmix_at(&mut m, (i + 1, j), (i + 1, j - 1))?;
                    }
                }
            }

            // reverse forward spiral row
            for ii in (0..rows).rev() {
                i = ii;
                if i % 2 == 0 {
                    j = cols - 1;
                    for jj in (1..cols).rev() {
                        j = jj;
                        unmix_at(&mut m, (i, j), (i, j - 1))?;
                    }
                    if i != 0 {
                        unmix_at(&mut m, (i, j - 1), (i - 1, j - 1))?;
                    }
                } else {
                    j = 0;
                    for jj in 0..cols - 1 {
                        j = jj;
                        unmix_at(&mut m, (i, j), (i, j + 1))?;
                    }
                    if i != 0 {
                        unmix_at(&mut m, (i, j + 1), (i - 1, j + 1))?;
                    }
                }
            }

            Ok(m)
        }
    }

    #[test]
    fn fast_ports_match_the_literal_ports_on_many_shapes() {
        for rows in 2..=13 {
            for cols in 2..=13 {
                let m = Array2::from_shape_fn((rows, cols), |(i, j)| {
                    ((i * 37 + j * 11 + i * j) % 256) as u8
                });
                let fast = spiral_mixing_plane(m.view());
                let slow = reference::reference_spiral(m.view());
                assert_eq!(fast.is_ok(), slow.is_ok(), "{rows}x{cols} forward ok-ness");
                if let (Ok(f), Ok(s)) = (fast, slow) {
                    assert_eq!(f, s, "{rows}x{cols} forward");
                }
                let fast = rev_spiral_mixing_plane(m.view()).unwrap();
                let slow = reference::reference_rev_spiral(m.view()).unwrap();
                assert_eq!(fast, slow, "{rows}x{cols} reverse");
            }
        }
    }

    #[test]
    fn py_index_wraps_negative_and_rejects_out_of_range() {
        assert_eq!(reference::py_index(-1, 4), Ok(3));
        assert_eq!(reference::py_index(3, 4), Ok(3));
        assert!(reference::py_index(4, 4).is_err());
        assert!(reference::py_index(-5, 4).is_err());
    }

    #[test]
    fn odd_rows_fail_like_python() {
        let m = Array2::<u8>::zeros((7, 8));
        assert!(spiral_mixing_plane(m.view()).is_err());
    }

    #[test]
    fn even_shapes_keep_shape_and_change_pixels() {
        let m = Array2::from_shape_fn((6, 10), |(i, j)| (i * 10 + j) as u8);
        let out = spiral_mixing_plane(m.view()).unwrap();
        assert_eq!(out.dim(), (6, 10));
        assert_ne!(out, m);
    }

    #[test]
    fn rev_spiral_undoes_spiral_on_even_shapes() {
        for (rows, cols) in [(2, 2), (6, 10), (10, 6), (8, 8)] {
            let m = Array2::from_shape_fn((rows, cols), |(i, j)| (i * 31 + j * 7) as u8);
            let mixed = spiral_mixing_plane(m.view()).unwrap();
            assert_eq!(rev_spiral_mixing_plane(mixed.view()).unwrap(), m);
        }
    }

    #[test]
    fn too_small_is_rejected() {
        let m = Array2::<u8>::zeros((1, 4));
        assert!(spiral_mixing_plane(m.view()).is_err());
    }
}
