//! DNA steps 5 to 7: encoding, substitution and decoding.
//!
//! Bases are u8 codes A=0, C=1, G=2, T=3. Rule numbers come from the rule
//! maps as 1 to 8, as in Python. Tables are generated from the Python class
//! attributes (`EncodingRules`, `srule1..8`, `rule1..8`).

use numpy::ndarray::{Array1, Array2, ArrayView2};

/// ENCODING[two bits][rule - 1] -> base (`Encryption.EncodingRules`).
pub(crate) const ENCODING: [[u8; 8]; 4] = [
    [0, 0, 1, 2, 1, 2, 3, 3],
    [1, 2, 0, 0, 3, 3, 1, 2],
    [2, 1, 3, 3, 0, 0, 2, 1],
    [3, 3, 2, 1, 2, 1, 0, 0],
];

/// SUBSTITUTION[rule - 1][dsm base][pixel base] -> base (`srule1..8[dM][base]`).
const SUBSTITUTION: [[[u8; 4]; 4]; 8] = [
    [[0, 1, 2, 3], [1, 3, 0, 2], [2, 0, 3, 1], [3, 2, 1, 0]],
    [[0, 1, 2, 3], [1, 3, 0, 2], [2, 0, 3, 1], [3, 2, 1, 0]],
    [[2, 0, 3, 1], [0, 1, 2, 3], [3, 2, 1, 0], [1, 3, 0, 2]],
    [[1, 3, 0, 2], [3, 2, 1, 0], [0, 1, 2, 3], [2, 0, 3, 1]],
    [[2, 0, 3, 1], [0, 1, 2, 3], [3, 2, 1, 0], [1, 3, 0, 2]],
    [[1, 3, 0, 2], [3, 2, 1, 0], [0, 1, 2, 3], [2, 0, 3, 1]],
    [[3, 2, 1, 0], [2, 0, 3, 1], [1, 3, 0, 2], [0, 1, 2, 3]],
    [[3, 2, 1, 0], [2, 0, 3, 1], [1, 3, 0, 2], [0, 1, 2, 3]],
];

/// REV_SUBSTITUTION[rule - 1][dsm base][base] -> base (`revrule1..8`);
/// undoes SUBSTITUTION for the same rule and key.
const REV_SUBSTITUTION: [[[u8; 4]; 4]; 8] = [
    [[0, 1, 2, 3], [2, 0, 3, 1], [1, 3, 0, 2], [3, 2, 1, 0]],
    [[0, 1, 2, 3], [2, 0, 3, 1], [1, 3, 0, 2], [3, 2, 1, 0]],
    [[1, 3, 0, 2], [0, 1, 2, 3], [3, 2, 1, 0], [2, 0, 3, 1]],
    [[2, 0, 3, 1], [3, 2, 1, 0], [0, 1, 2, 3], [1, 3, 0, 2]],
    [[1, 3, 0, 2], [0, 1, 2, 3], [3, 2, 1, 0], [2, 0, 3, 1]],
    [[2, 0, 3, 1], [3, 2, 1, 0], [0, 1, 2, 3], [1, 3, 0, 2]],
    [[3, 2, 1, 0], [1, 3, 0, 2], [2, 0, 3, 1], [0, 1, 2, 3]],
    [[3, 2, 1, 0], [1, 3, 0, 2], [2, 0, 3, 1], [0, 1, 2, 3]],
];

/// DECODING[rule - 1][base] -> two bits (`rule1..8` dictionaries).
const DECODING: [[u8; 4]; 8] = [
    [0, 1, 2, 3],
    [0, 2, 1, 3],
    [1, 0, 3, 2],
    [1, 3, 0, 2],
    [2, 0, 3, 1],
    [2, 3, 0, 1],
    [3, 1, 2, 0],
    [3, 2, 1, 0],
];

/// Check that a value is a base code (0 to 3) and return it as an index.
fn base_index(base: u8) -> Result<usize, String> {
    match base {
        0..=3 => Ok(usize::from(base)),
        _ => Err(format!("base code {base} is not in 0..=3")),
    }
}

/// Map a rule-map value (1 to 8) to a table index.
fn rule_index(rule: u8) -> Result<usize, String> {
    match rule {
        1..=8 => Ok(usize::from(rule - 1)),
        _ => Err(format!("rule {rule} is not in 1..=8")),
    }
}

/// Check that a per-pixel table has one row per pixel and 4 columns.
fn check_rows(name: &str, table: ArrayView2<u8>, pixels: usize) -> Result<(), String> {
    if table.dim() != (pixels, 4) {
        return Err(format!(
            "{name} must have shape ({pixels}, 4), got {:?}",
            table.dim()
        ));
    }
    Ok(())
}

/// Step 5: split each pixel into four 2-bit pairs (high bits first) and map
/// pair k with rule `rm[p][k]`. Returns one row of 4 bases per pixel.
pub fn encode(image: ArrayView2<u8>, rm: ArrayView2<u8>) -> Result<Array2<u8>, String> {
    let pixels = image.len();
    check_rows("rule map", rm, pixels)?;
    let mut out = Array2::zeros((pixels, 4));
    for (p, &pixel) in image.iter().enumerate() {
        for k in 0..4 {
            let bits = usize::from((pixel >> (6 - 2 * k)) & 0b11);
            out[[p, k]] = ENCODING[bits][rule_index(rm[[p, k]])?];
        }
    }
    Ok(out)
}

/// Step 6: substitute base k of pixel p using rule `rm[p][k]`, keyed by the
/// DNA substitution map base `dsm[p * 4 + k]`.
pub fn substitute(
    encoded: ArrayView2<u8>,
    dsm: &[u8],
    rm: ArrayView2<u8>,
) -> Result<Array2<u8>, String> {
    substitute_with(&SUBSTITUTION, encoded, dsm, rm)
}

/// Reverse of step 6 (`Decryption.rSubstitution`): same keys, inverse table.
pub fn rev_substitute(
    substituted: ArrayView2<u8>,
    dsm: &[u8],
    rm: ArrayView2<u8>,
) -> Result<Array2<u8>, String> {
    substitute_with(&REV_SUBSTITUTION, substituted, dsm, rm)
}

/// Shared lookup loop for forward and reverse substitution.
fn substitute_with(
    table: &[[[u8; 4]; 4]; 8],
    encoded: ArrayView2<u8>,
    dsm: &[u8],
    rm: ArrayView2<u8>,
) -> Result<Array2<u8>, String> {
    let pixels = encoded.nrows();
    check_rows("encoded image", encoded, pixels)?;
    check_rows("rule map", rm, pixels)?;
    if dsm.len() != pixels * 4 {
        return Err(format!(
            "dsm must have {} bases, got {}",
            pixels * 4,
            dsm.len()
        ));
    }
    let mut out = Array2::zeros((pixels, 4));
    for p in 0..pixels {
        for k in 0..4 {
            let rule = rule_index(rm[[p, k]])?;
            let key = base_index(dsm[p * 4 + k])?;
            out[[p, k]] = table[rule][key][base_index(encoded[[p, k]])?];
        }
    }
    Ok(out)
}

/// Step 7: turn each pixel's 4 bases back into a byte, high bits first,
/// decoding base k with rule `rm[p][k]`. Returns one value per pixel.
pub fn decode(bases: ArrayView2<u8>, rm: ArrayView2<u8>) -> Result<Array1<u8>, String> {
    let pixels = bases.nrows();
    check_rows("bases", bases, pixels)?;
    check_rows("rule map", rm, pixels)?;
    let mut out = Array1::zeros(pixels);
    for p in 0..pixels {
        let mut value = 0u8;
        for k in 0..4 {
            let bits = DECODING[rule_index(rm[[p, k]])?][base_index(bases[[p, k]])?];
            value = (value << 2) | bits;
        }
        out[p] = value;
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use numpy::ndarray::array;

    #[test]
    fn encode_splits_high_bits_first() {
        // 0b00_01_10_11 with rule 1 everywhere: 00->A, 01->C, 10->G, 11->T
        let out = encode(
            array![[0b0001_1011u8]].view(),
            array![[1u8, 1, 1, 1]].view(),
        );
        assert_eq!(out.unwrap(), array![[0u8, 1, 2, 3]]);
    }

    #[test]
    fn substitute_reads_key_then_base() {
        // srule3["A"]["C"] is "A": rule 3, key A, base C -> A
        let out = substitute(
            array![[1u8, 1, 1, 1]].view(),
            &[0, 0, 0, 0],
            array![[3u8, 3, 3, 3]].view(),
        );
        assert_eq!(out.unwrap(), array![[0u8, 0, 0, 0]]);
    }

    #[test]
    fn rev_substitute_undoes_substitute_for_every_rule_and_key() {
        for rule in 1..=8u8 {
            for key in 0..4u8 {
                let bases = array![[0u8, 1, 2, 3]];
                let rm = array![[rule; 4]];
                let dsm = [key; 4];
                let sub = substitute(bases.view(), &dsm, rm.view()).unwrap();
                let back = rev_substitute(sub.view(), &dsm, rm.view()).unwrap();
                assert_eq!(back, bases);
            }
        }
    }

    #[test]
    fn substitute_rejects_short_dsm() {
        let r = substitute(
            array![[0u8, 0, 0, 0]].view(),
            &[0, 0],
            array![[1u8, 1, 1, 1]].view(),
        );
        assert!(r.is_err());
    }

    #[test]
    fn decode_inverts_encode_with_the_same_rules() {
        let image = array![[0u8, 27, 128, 255]];
        let rm = array![[1u8, 2, 3, 4], [5, 6, 7, 8], [8, 1, 2, 3], [4, 5, 6, 7]];
        let bases = encode(image.view(), rm.view()).unwrap();
        assert_eq!(
            decode(bases.view(), rm.view()).unwrap(),
            array![0u8, 27, 128, 255]
        );
    }

    #[test]
    fn encode_rejects_bad_rules_and_shapes() {
        assert!(encode(array![[0u8]].view(), array![[0u8, 1, 1, 1]].view()).is_err());
        assert!(encode(array![[0u8, 1]].view(), array![[1u8, 1, 1, 1]].view()).is_err());
    }
}
