//! Rust core of the DNA image cipher, exposed to Python as `dna_core`.
//!
//! Ported step by step from `src/cryptosystem.py`; every function must match
//! the Python baseline in `baseline/` byte for byte. Modules mirror the cipher
//! steps; `bindings` is the only one that knows about Python.

mod acm;
mod bindings;
mod cipher;
mod dna;
mod keys;
mod mixing;
mod operator;
mod spiral;

use pyo3::prelude::*;

#[pymodule]
fn dna_core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(bindings::apply_operator, m)?)?;
    m.add_function(wrap_pyfunction!(bindings::apply_rev_operator, m)?)?;
    m.add_function(wrap_pyfunction!(bindings::inter_mix, m)?)?;
    m.add_function(wrap_pyfunction!(bindings::mix_rows, m)?)?;
    m.add_function(wrap_pyfunction!(bindings::spiral_mixing, m)?)?;
    m.add_function(wrap_pyfunction!(bindings::dna_encode, m)?)?;
    m.add_function(wrap_pyfunction!(bindings::dna_substitute, m)?)?;
    m.add_function(wrap_pyfunction!(bindings::dna_decode, m)?)?;
    m.add_function(wrap_pyfunction!(bindings::dna_rev_substitute, m)?)?;
    m.add_function(wrap_pyfunction!(bindings::rev_spiral_mixing, m)?)?;
    m.add_function(wrap_pyfunction!(bindings::rev_mix_rows, m)?)?;
    m.add_function(wrap_pyfunction!(bindings::rev_inter_mix, m)?)?;
    m.add_function(wrap_pyfunction!(bindings::apply_acm, m)?)?;
    m.add_function(wrap_pyfunction!(bindings::rev_apply_acm, m)?)?;
    m.add_function(wrap_pyfunction!(bindings::encrypt, m)?)?;
    m.add_function(wrap_pyfunction!(bindings::decrypt, m)?)?;
    m.add_function(wrap_pyfunction!(bindings::derive_keys, m)?)?;
    Ok(())
}
