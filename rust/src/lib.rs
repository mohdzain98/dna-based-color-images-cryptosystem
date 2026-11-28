//! Rust core of the DNA image cipher, exposed to Python as `dna_core`.
//!
//! Ported step by step from `src/cryptosystem.py`; every function must match
//! the Python baseline in `baseline/` byte for byte.

use numpy::ndarray::{Array2, ArrayView2, Zip};
use numpy::{IntoPyArray, PyArray2, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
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

#[pymodule]
fn dna_core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(apply_operator, m)?)?;
    m.add_function(wrap_pyfunction!(inter_mix, m)?)?;
    m.add_function(wrap_pyfunction!(mix_rows, m)?)?;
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
