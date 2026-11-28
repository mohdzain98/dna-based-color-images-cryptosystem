//! Rust core of the DNA image cipher, exposed to Python as `dna_core`.
//!
//! Ported step by step from `src/cryptosystem.py`; every function must match
//! the Python baseline in `baseline/` byte for byte.

use numpy::ndarray::Zip;
use numpy::{IntoPyArray, PyArray2, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

/// The cipher's operator: ((a + 1) * (b + 1) % 257) - 1.
///
/// 257 is prime, so the product is never 0 mod 257 and the result fits in u8.
pub fn op(a: u8, b: u8) -> u8 {
    ((u32::from(a) + 1) * (u32::from(b) + 1) % 257 - 1) as u8
}

/// Apply `op` element-wise to two arrays of the same shape.
#[pyfunction]
fn apply_operator<'py>(
    py: Python<'py>,
    a: PyReadonlyArray2<'py, u8>,
    b: PyReadonlyArray2<'py, u8>,
) -> PyResult<Bound<'py, PyArray2<u8>>> {
    let (a, b) = (a.as_array(), b.as_array());
    if a.dim() != b.dim() {
        return Err(PyValueError::new_err("shapes differ"));
    }
    let out = Zip::from(&a).and(&b).map_collect(|&x, &y| op(x, y));
    Ok(out.into_pyarray(py))
}

#[pymodule]
fn dna_core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(apply_operator, m)?)?;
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
