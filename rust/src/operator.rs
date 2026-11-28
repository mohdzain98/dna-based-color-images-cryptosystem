//! The cipher's novel operator ⊗, its inverse, and their element-wise forms.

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

/// Modular inverses mod 257, built at compile time by Fermat: x^255 mod 257.
const INV_257: [u32; 257] = {
    let mut table = [0u32; 257];
    let mut x = 1;
    while x < 257 {
        let (mut base, mut exp, mut acc) = (x as u32, 255u32, 1u32);
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc * base % 257;
            }
            base = base * base % 257;
            exp >>= 1;
        }
        table[x] = acc;
        x += 1;
    }
    table
};

/// Inverse of `op` in its first argument: rev_op(op(a, b), b) == a.
///
/// Matches `Decryption.reverseNovelOperator`: ((c + 1) * inv(b + 1) % 257) - 1.
pub fn rev_op(c: u8, b: u8) -> u8 {
    let inv = INV_257[usize::from(b) + 1];
    ((u32::from(c) + 1) * inv % 257 - 1) as u8
}

/// Apply `rev_op` element-wise; callers must pass arrays of the same shape.
pub fn operate_rev(c: ArrayView2<u8>, b: ArrayView2<u8>) -> Array2<u8> {
    Zip::from(&c).and(&b).map_collect(|&x, &y| rev_op(x, y))
}

#[cfg(test)]
mod tests {
    use super::{op, rev_op};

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

    #[test]
    fn rev_op_inverts_op_for_all_inputs() {
        for a in 0..=255u8 {
            for b in 0..=255u8 {
                assert_eq!(rev_op(op(a, b), b), a);
            }
        }
    }
}
