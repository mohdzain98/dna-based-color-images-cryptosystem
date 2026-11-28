//! Spiral mixing (step 4), ported literally from `Encryption.SpiralMixing`.

use numpy::ndarray::{Array2, ArrayView2};

use crate::operator::op;

/// Python-style index: negative values count from the end, others must be in range.
fn py_index(k: i64, len: usize) -> Result<usize, String> {
    let wrapped = if k < 0 { k + len as i64 } else { k };
    if (0..len as i64).contains(&wrapped) {
        Ok(wrapped as usize)
    } else {
        Err(format!("index {k} is out of bounds for size {len}"))
    }
}

/// m[target] = m[target] ⊗ m[source], with Python indexing rules.
fn mix_at(m: &mut Array2<u8>, target: (i64, i64), source: (i64, i64)) -> Result<(), String> {
    let (rows, cols) = m.dim();
    let t = (py_index(target.0, rows)?, py_index(target.1, cols)?);
    let s = (py_index(source.0, rows)?, py_index(source.1, cols)?);
    m[t] = op(m[t], m[s]);
    Ok(())
}

/// Spiral mixing in four directions: forward row, forward column, backward
/// row, backward column.
///
/// A literal port of `Encryption.SpiralMixing`: like the Python loops, `i`
/// and `j` keep their last value between phases and negative indices wrap.
/// Returns Err where Python raises IndexError (e.g. an odd number of rows).
pub fn spiral_mixing_plane(mat: ArrayView2<u8>) -> Result<Array2<u8>, String> {
    let mut m = mat.to_owned();
    let (rows, cols) = (m.nrows() as i64, m.ncols() as i64);
    if rows < 2 || cols < 2 {
        return Err("spiral mixing needs at least 2 rows and 2 columns".into());
    }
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

#[cfg(test)]
mod tests {
    use super::*;
    use numpy::ndarray::Array2;

    #[test]
    fn py_index_wraps_negative_and_rejects_out_of_range() {
        assert_eq!(py_index(-1, 4), Ok(3));
        assert_eq!(py_index(3, 4), Ok(3));
        assert!(py_index(4, 4).is_err());
        assert!(py_index(-5, 4).is_err());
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
    fn too_small_is_rejected() {
        let m = Array2::<u8>::zeros((1, 4));
        assert!(spiral_mixing_plane(m.view()).is_err());
    }
}
