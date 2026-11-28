//! Rust core of the DNA image cipher, exposed to Python as `dna_core`.
//!
//! Ported step by step from `src/cryptosystem.py`; every function must match
//! the Python baseline in `baseline/` byte for byte.

use numpy::ndarray::{Array2, ArrayView2, Zip};
use numpy::{IntoPyArray, PyArray2, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::{PyIndexError, PyValueError};
use pyo3::prelude::*;

/// The cipher's operator: ((a + 1) * (b + 1) % 257) - 1.
///
/// 257 is prime, so the product is never 0 mod 257 and the result fits in u8.
pub fn op(a: u8, b: u8) -> u8 {
    ((u32::from(a) + 1) * (u32::from(b) + 1) % 257 - 1) as u8
}

/// Apply `op` element-wise; callers must pass arrays of the same shape.
fn operate(a: ArrayView2<u8>, b: ArrayView2<u8>) -> Array2<u8> {
    Zip::from(&a).and(&b).map_collect(|&x, &y| op(x, y))
}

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

fn same_shape(arrays: &[ArrayView2<u8>]) -> PyResult<()> {
    if arrays.windows(2).any(|w| w[0].dim() != w[1].dim()) {
        return Err(PyValueError::new_err("shapes differ"));
    }
    Ok(())
}

/// Apply `op` element-wise to two arrays of the same shape.
#[pyfunction]
fn apply_operator<'py>(
    py: Python<'py>,
    a: PyReadonlyArray2<'py, u8>,
    b: PyReadonlyArray2<'py, u8>,
) -> PyResult<Bound<'py, PyArray2<u8>>> {
    let (a, b) = (a.as_array(), b.as_array());
    same_shape(&[a, b])?;
    Ok(operate(a, b).into_pyarray(py))
}

type Planes<'py> = (
    Bound<'py, PyArray2<u8>>,
    Bound<'py, PyArray2<u8>>,
    Bound<'py, PyArray2<u8>>,
);

/// Python entry for step 1: inter_mix(r, g, b) -> (rd, gd, bd).
#[pyfunction]
fn inter_mix<'py>(
    py: Python<'py>,
    r: PyReadonlyArray2<'py, u8>,
    g: PyReadonlyArray2<'py, u8>,
    b: PyReadonlyArray2<'py, u8>,
) -> PyResult<Planes<'py>> {
    let (r, g, b) = (r.as_array(), g.as_array(), b.as_array());
    same_shape(&[r, g, b])?;
    let (rd, gd, bd) = inter_mix_planes(r, g, b);
    Ok((
        rd.into_pyarray(py),
        gd.into_pyarray(py),
        bd.into_pyarray(py),
    ))
}

/// Python entry for step 2: mix_rows(channel, iv) -> channel.
#[pyfunction]
fn mix_rows<'py>(
    py: Python<'py>,
    channel: PyReadonlyArray2<'py, u8>,
    iv: PyReadonlyArray1<'py, u8>,
) -> PyResult<Bound<'py, PyArray2<u8>>> {
    let channel = channel.as_array();
    let iv = iv.as_array();
    if iv.len() < channel.nrows() {
        return Err(PyValueError::new_err("iv needs one value per row"));
    }
    let iv: Vec<u8> = iv.iter().copied().collect();
    Ok(mix_rows_plane(channel, &iv).into_pyarray(py))
}

/// Python entry for step 4: spiral_mixing(channel) -> channel.
#[pyfunction]
fn spiral_mixing<'py>(
    py: Python<'py>,
    channel: PyReadonlyArray2<'py, u8>,
) -> PyResult<Bound<'py, PyArray2<u8>>> {
    let out = spiral_mixing_plane(channel.as_array()).map_err(PyIndexError::new_err)?;
    Ok(out.into_pyarray(py))
}

#[pymodule]
fn dna_core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(apply_operator, m)?)?;
    m.add_function(wrap_pyfunction!(inter_mix, m)?)?;
    m.add_function(wrap_pyfunction!(mix_rows, m)?)?;
    m.add_function(wrap_pyfunction!(spiral_mixing, m)?)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::op;

    #[test]
    fn op_matches_formula_for_all_inputs() {
        for a in 0..=255u32 {
            for b in 0..=255u32 {
                let expected = ((a + 1) * (b + 1) % 257 - 1) as u8;
                assert_eq!(op(a as u8, b as u8), expected);
            }
        }
    }

    #[test]
    fn op_known_values() {
        assert_eq!(op(0, 0), 0); // 1 * 1 % 257 - 1
        assert_eq!(op(255, 255), 0); // 256 * 256 = 65536 = 1 mod 257
        assert_eq!(op(255, 0), 255); // 256 * 1 - 1
    }
}
