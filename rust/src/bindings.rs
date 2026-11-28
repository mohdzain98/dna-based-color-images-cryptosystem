//! Python-facing functions: convert NumPy arrays, validate shapes, map errors.

use numpy::ndarray::{stack, ArrayView2, Axis};
use numpy::{
    IntoPyArray, PyArray1, PyArray2, PyArray3, PyReadonlyArray1, PyReadonlyArray2, PyReadonlyArray3,
};
use pyo3::exceptions::{PyIndexError, PyValueError};
use pyo3::prelude::*;

use crate::acm::{acm_plane, rev_acm_plane};
use crate::cipher::{self, CipherFn, Keys};
use crate::dna;
use crate::keys;
use crate::mixing::{inter_mix_planes, mix_rows_plane, rev_inter_mix_planes, rev_mix_rows_plane};
use crate::operator::{operate, operate_rev};
use crate::spiral::{rev_spiral_mixing_plane, spiral_mixing_plane};

type Planes<'py> = (
    Bound<'py, PyArray2<u8>>,
    Bound<'py, PyArray2<u8>>,
    Bound<'py, PyArray2<u8>>,
);

fn same_shape(arrays: &[ArrayView2<u8>]) -> PyResult<()> {
    if arrays.windows(2).any(|w| w[0].dim() != w[1].dim()) {
        return Err(PyValueError::new_err("shapes differ"));
    }
    Ok(())
}

/// Apply `op` element-wise to two arrays of the same shape.
#[pyfunction]
pub fn apply_operator<'py>(
    py: Python<'py>,
    a: PyReadonlyArray2<'py, u8>,
    b: PyReadonlyArray2<'py, u8>,
) -> PyResult<Bound<'py, PyArray2<u8>>> {
    let (a, b) = (a.as_array(), b.as_array());
    same_shape(&[a, b])?;
    Ok(operate(a, b).into_pyarray(py))
}

/// Apply the inverse operator element-wise: apply_rev_operator(op(a, b), b) == a.
#[pyfunction]
pub fn apply_rev_operator<'py>(
    py: Python<'py>,
    c: PyReadonlyArray2<'py, u8>,
    b: PyReadonlyArray2<'py, u8>,
) -> PyResult<Bound<'py, PyArray2<u8>>> {
    let (c, b) = (c.as_array(), b.as_array());
    same_shape(&[c, b])?;
    Ok(operate_rev(c, b).into_pyarray(py))
}

/// Python entry for step 1: inter_mix(r, g, b) -> (rd, gd, bd).
#[pyfunction]
pub fn inter_mix<'py>(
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
pub fn mix_rows<'py>(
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
pub fn spiral_mixing<'py>(
    py: Python<'py>,
    channel: PyReadonlyArray2<'py, u8>,
) -> PyResult<Bound<'py, PyArray2<u8>>> {
    let out = spiral_mixing_plane(channel.as_array()).map_err(PyIndexError::new_err)?;
    Ok(out.into_pyarray(py))
}

/// Python entry for step 5: dna_encode(channel, rm) -> (pixels, 4) base codes.
#[pyfunction]
pub fn dna_encode<'py>(
    py: Python<'py>,
    channel: PyReadonlyArray2<'py, u8>,
    rm: PyReadonlyArray2<'py, u8>,
) -> PyResult<Bound<'py, PyArray2<u8>>> {
    let out = dna::encode(channel.as_array(), rm.as_array()).map_err(PyValueError::new_err)?;
    Ok(out.into_pyarray(py))
}

/// Python entry for step 6: dna_substitute(encoded, dsm, rm3) -> base codes.
#[pyfunction]
pub fn dna_substitute<'py>(
    py: Python<'py>,
    encoded: PyReadonlyArray2<'py, u8>,
    dsm: PyReadonlyArray1<'py, u8>,
    rm: PyReadonlyArray2<'py, u8>,
) -> PyResult<Bound<'py, PyArray2<u8>>> {
    let dsm: Vec<u8> = dsm.as_array().iter().copied().collect();
    let out =
        dna::substitute(encoded.as_array(), &dsm, rm.as_array()).map_err(PyValueError::new_err)?;
    Ok(out.into_pyarray(py))
}

/// Python entry for step 7: dna_decode(bases, rm4) -> one byte per pixel.
#[pyfunction]
pub fn dna_decode<'py>(
    py: Python<'py>,
    bases: PyReadonlyArray2<'py, u8>,
    rm: PyReadonlyArray2<'py, u8>,
) -> PyResult<Bound<'py, PyArray1<u8>>> {
    let out = dna::decode(bases.as_array(), rm.as_array()).map_err(PyValueError::new_err)?;
    Ok(out.into_pyarray(py))
}

/// Python entry for reverse step 6: dna_rev_substitute(bases, dsm, rm3).
#[pyfunction]
pub fn dna_rev_substitute<'py>(
    py: Python<'py>,
    bases: PyReadonlyArray2<'py, u8>,
    dsm: PyReadonlyArray1<'py, u8>,
    rm: PyReadonlyArray2<'py, u8>,
) -> PyResult<Bound<'py, PyArray2<u8>>> {
    let dsm: Vec<u8> = dsm.as_array().iter().copied().collect();
    let out = dna::rev_substitute(bases.as_array(), &dsm, rm.as_array())
        .map_err(PyValueError::new_err)?;
    Ok(out.into_pyarray(py))
}

/// Python entry for reverse step 4: rev_spiral_mixing(channel) -> channel.
#[pyfunction]
pub fn rev_spiral_mixing<'py>(
    py: Python<'py>,
    channel: PyReadonlyArray2<'py, u8>,
) -> PyResult<Bound<'py, PyArray2<u8>>> {
    let out = rev_spiral_mixing_plane(channel.as_array()).map_err(PyIndexError::new_err)?;
    Ok(out.into_pyarray(py))
}

/// Python entry for reverse step 2: rev_mix_rows(channel, iv) -> channel.
#[pyfunction]
pub fn rev_mix_rows<'py>(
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
    Ok(rev_mix_rows_plane(channel, &iv).into_pyarray(py))
}

/// Python entry for reverse step 1: rev_inter_mix(rd, gd, bd) -> (r, g, b).
#[pyfunction]
pub fn rev_inter_mix<'py>(
    py: Python<'py>,
    rd: PyReadonlyArray2<'py, u8>,
    gd: PyReadonlyArray2<'py, u8>,
    bd: PyReadonlyArray2<'py, u8>,
) -> PyResult<Planes<'py>> {
    let (rd, gd, bd) = (rd.as_array(), gd.as_array(), bd.as_array());
    same_shape(&[rd, gd, bd])?;
    let (r, g, b) = rev_inter_mix_planes(rd, gd, bd);
    Ok((r.into_pyarray(py), g.into_pyarray(py), b.into_pyarray(py)))
}

/// Run a per-plane step on all three channels after checking their shapes.
fn per_plane<'py>(
    py: Python<'py>,
    planes: [PyReadonlyArray2<'py, u8>; 3],
    step: fn(ArrayView2<u8>) -> Result<numpy::ndarray::Array2<u8>, String>,
) -> PyResult<Planes<'py>> {
    let views = planes.each_ref().map(|p| p.as_array());
    same_shape(&views)?;
    let [r, g, b] = views.map(step);
    let (r, g, b) = (
        r.map_err(PyValueError::new_err)?,
        g.map_err(PyValueError::new_err)?,
        b.map_err(PyValueError::new_err)?,
    );
    Ok((r.into_pyarray(py), g.into_pyarray(py), b.into_pyarray(py)))
}

/// Python entry for step 3: apply_acm(r, g, b) -> (r, g, b).
#[pyfunction]
pub fn apply_acm<'py>(
    py: Python<'py>,
    r: PyReadonlyArray2<'py, u8>,
    g: PyReadonlyArray2<'py, u8>,
    b: PyReadonlyArray2<'py, u8>,
) -> PyResult<Planes<'py>> {
    per_plane(py, [r, g, b], acm_plane)
}

/// Python entry for reverse step 3: rev_apply_acm(r, g, b) -> (r, g, b).
#[pyfunction]
pub fn rev_apply_acm<'py>(
    py: Python<'py>,
    r: PyReadonlyArray2<'py, u8>,
    g: PyReadonlyArray2<'py, u8>,
    b: PyReadonlyArray2<'py, u8>,
) -> PyResult<Planes<'py>> {
    per_plane(py, [r, g, b], rev_acm_plane)
}

/// Shared body of `encrypt` and `decrypt`: split a BGR image, run `run`,
/// and merge the r, g, b result back into BGR order like cv2.
#[allow(clippy::too_many_arguments)]
fn run_cipher<'py>(
    py: Python<'py>,
    image: PyReadonlyArray3<'py, u8>,
    iv: PyReadonlyArray1<'py, u8>,
    rm1: PyReadonlyArray2<'py, u8>,
    rm3: PyReadonlyArray2<'py, u8>,
    rm4: PyReadonlyArray2<'py, u8>,
    dsm: PyReadonlyArray1<'py, u8>,
    parallel: bool,
    run: CipherFn,
) -> PyResult<Bound<'py, PyArray3<u8>>> {
    let image = image.as_array();
    if image.shape()[2] != 3 {
        return Err(PyValueError::new_err("image must have 3 channels (BGR)"));
    }
    let iv: Vec<u8> = iv.as_array().iter().copied().collect();
    let dsm: Vec<u8> = dsm.as_array().iter().copied().collect();
    let keys = Keys {
        iv: &iv,
        rm1: rm1.as_array(),
        rm3: rm3.as_array(),
        rm4: rm4.as_array(),
        dsm: &dsm,
    };
    let channel = |c: usize| image.index_axis(Axis(2), c);
    let (r, g, b) = (channel(2), channel(1), channel(0));
    // the Rust work needs no Python objects, so other Python threads can run
    let [r, g, b] = py
        .allow_threads(|| run(r, g, b, &keys, parallel))
        .map_err(PyValueError::new_err)?;
    let bgr = stack(Axis(2), &[b.view(), g.view(), r.view()])
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(bgr.into_pyarray(py))
}

/// Encrypt a BGR image (as read by cv2) with key-derived inputs from Python.
/// `parallel` runs the three channels on separate threads.
#[pyfunction]
#[pyo3(signature = (image, iv, rm1, rm3, rm4, dsm, parallel = true))]
#[allow(clippy::too_many_arguments)] // mirrors Python's key inputs one-to-one
pub fn encrypt<'py>(
    py: Python<'py>,
    image: PyReadonlyArray3<'py, u8>,
    iv: PyReadonlyArray1<'py, u8>,
    rm1: PyReadonlyArray2<'py, u8>,
    rm3: PyReadonlyArray2<'py, u8>,
    rm4: PyReadonlyArray2<'py, u8>,
    dsm: PyReadonlyArray1<'py, u8>,
    parallel: bool,
) -> PyResult<Bound<'py, PyArray3<u8>>> {
    run_cipher(py, image, iv, rm1, rm3, rm4, dsm, parallel, cipher::encrypt)
}

/// Decrypt a BGR cipher image with the same key-derived inputs.
#[pyfunction]
#[pyo3(signature = (image, iv, rm1, rm3, rm4, dsm, parallel = true))]
#[allow(clippy::too_many_arguments)] // mirrors Python's key inputs one-to-one
pub fn decrypt<'py>(
    py: Python<'py>,
    image: PyReadonlyArray3<'py, u8>,
    iv: PyReadonlyArray1<'py, u8>,
    rm1: PyReadonlyArray2<'py, u8>,
    rm3: PyReadonlyArray2<'py, u8>,
    rm4: PyReadonlyArray2<'py, u8>,
    dsm: PyReadonlyArray1<'py, u8>,
    parallel: bool,
) -> PyResult<Bound<'py, PyArray3<u8>>> {
    run_cipher(py, image, iv, rm1, rm3, rm4, dsm, parallel, cipher::decrypt)
}

type KeyArrays<'py> = (
    Bound<'py, PyArray1<u8>>,
    Bound<'py, PyArray2<u8>>,
    Bound<'py, PyArray2<u8>>,
    Bound<'py, PyArray2<u8>>,
    Bound<'py, PyArray1<u8>>,
);

/// Key setup: derive_keys(key, height, width) -> (iv, rm1, rm3, rm4, dsm),
/// the same values as Python's build_params, with DSM bases as u8 codes.
#[pyfunction]
pub fn derive_keys<'py>(
    py: Python<'py>,
    key: &str,
    height: usize,
    width: usize,
) -> PyResult<KeyArrays<'py>> {
    let p = py
        .allow_threads(|| keys::derive(key, height, width))
        .map_err(PyValueError::new_err)?;
    Ok((
        p.iv.into_pyarray(py),
        p.rm1.into_pyarray(py),
        p.rm3.into_pyarray(py),
        p.rm4.into_pyarray(py),
        p.dsm.into_pyarray(py),
    ))
}
