//! The cipher's novel operator ⊗ and its element-wise form over images.

use numpy::ndarray::{Array2, ArrayView2, Zip};

/// The cipher's operator: ((a + 1) * (b + 1) % 257) - 1.
///
/// 257 is prime, so the product is never 0 mod 257 and the result fits in u8.
pub fn op(a: u8, b: u8) -> u8 {
    ((u32::from(a) + 1) * (u32::from(b) + 1) % 257 - 1) as u8
}

/// Apply `op` element-wise; callers must pass arrays of the same shape.
pub fn operate(a: ArrayView2<u8>, b: ArrayView2<u8>) -> Array2<u8> {
    Zip::from(&a).and(&b).map_collect(|&x, &y| op(x, y))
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
