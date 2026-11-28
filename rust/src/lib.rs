//! Rust core of the DNA image cipher, exposed to Python as `dna_core`.
//!
//! Ported step by step from `src/cryptosystem.py`; every function must match
//! the Python baseline in `baseline/` byte for byte.

use pyo3::prelude::*;

/// The cipher's operator: ((a + 1) * (b + 1) % 257) - 1.
///
/// 257 is prime, so the product is never 0 mod 257 and the result fits in u8.
pub fn op(a: u8, b: u8) -> u8 {
    ((u32::from(a) + 1) * (u32::from(b) + 1) % 257 - 1) as u8
}

#[pymodule]
fn dna_core(_m: &Bound<'_, PyModule>) -> PyResult<()> {
    Ok(())
}
