//! DNA steps 5 to 7: encoding, substitution and decoding.
//!
//! Bases are u8 codes A=0, C=1, G=2, T=3. Rule numbers come from the rule
//! maps as 1 to 8, as in Python. Tables are generated from the Python class
//! attributes (`EncodingRules`, `srule1..8`, `rule1..8`).

use numpy::ndarray::{Array2, ArrayView2};

/// ENCODING[two bits][rule - 1] -> base (`Encryption.EncodingRules`).
const ENCODING: [[u8; 8]; 4] = [
    [0, 0, 1, 2, 1, 2, 3, 3],
    [1, 2, 0, 0, 3, 3, 1, 2],
    [2, 1, 3, 3, 0, 0, 2, 1],
    [3, 3, 2, 1, 2, 1, 0, 0],
];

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
    fn encode_rejects_bad_rules_and_shapes() {
        assert!(encode(array![[0u8]].view(), array![[0u8, 1, 1, 1]].view()).is_err());
        assert!(encode(array![[0u8, 1]].view(), array![[1u8, 1, 1, 1]].view()).is_err());
    }
}
