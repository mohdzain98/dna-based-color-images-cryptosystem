//! Key setup: derive the IV, rule maps and DNA substitution map from a key.
//!
//! A literal port of `Cryptosystem.generateInitials`, `twoDMCCM`,
//! `getChaoticMap`, `getfloorIV`, `getRuleMap`, `binaryEquivalent` and
//! `getDSMMap`. Floating-point operations run in the same order as Python and
//! `tan`/`atan` use the same system math library, so results match exactly.

use numpy::ndarray::Array2;

use crate::dna::ENCODING;

pub const MIN_KEY_BITS: usize = 240;
const MAP_COUNT: usize = 6;
const MASK_255: f64 = 255.0; // (2**31 - 1) % 2**8 in the Python code
const INT_MAX_31: f64 = 2_147_483_647.0; // 2**31 - 1

/// Key-derived inputs of the cipher (`CipherParams` in Python).
pub struct Params {
    pub iv: Vec<u8>,
    pub rm1: Array2<u8>,
    pub rm3: Array2<u8>,
    pub rm4: Array2<u8>,
    pub dsm: Vec<u8>,
}

/// Map parameters a, b and start point x0, y0 (`generateInitials`).
pub fn initials(key: &[u8]) -> (f64, f64, f64, f64) {
    // sum of bit * 2**(end - i) / 2**scale for i in start..end, in Python's order
    let field = |start: usize, end: usize, scale: i32| {
        (start..end).fold(0.0f64, |acc, i| {
            let term = f64::from(key[i]) * 2f64.powi((end - i) as i32);
            acc + term / 2f64.powi(scale)
        })
    };
    let (a0, b0) = (field(0, 40, 40), field(40, 80, 40));
    let (x, y, t) = (field(80, 120, 40), field(120, 160, 40), field(160, 200, 40));
    let (c1, c2) = (field(200, 220, 20), field(220, 240, 20));
    let a = (a0 + t * c1) % 5.0 + 16.0;
    let b = (b0 + t * c2) % 5.0 + 16.0;
    let x0 = (x + t * c1) % 2.0 - 1.0;
    let y0 = (y + t * c2) % 2.0 - 1.0;
    (a, b, x0, y0)
}

/// One step of the 2D multiple collapse chaotic map (`twoDMCCM`).
pub fn two_d_mccm(a: f64, b: f64, x: f64, y: f64) -> (f64, f64) {
    let pi = std::f64::consts::PI;
    let x1 = (b / (10.0 * a * y) + (a * pi * x).tan()).atan();
    let y1 = (b / (a * x) + (10.0 * a * pi * y).tan()).atan();
    (x1, y1)
}

/// `len` successive map points starting after (x0, y0) (`getChaoticMap`).
pub fn chaotic_map(a: f64, b: f64, x0: f64, y0: f64, len: usize) -> Vec<(f64, f64)> {
    let mut point = (x0, y0);
    (0..len)
        .map(|_| {
            point = two_d_mccm(a, b, point.0, point.1);
            point
        })
        .collect()
}

/// One IV value per row, clamped to 255 (`getfloorIV` with pd = 8).
pub fn floor_iv(map: &[(f64, f64)]) -> Vec<u8> {
    map.iter()
        .map(|&(x, y)| {
            let value = (x.abs() * y.abs() * INT_MAX_31).floor() as u64 % 257;
            value.min(255) as u8
        })
        .collect()
}

/// Rule map with 4 rules (1 to 8) per pixel (`getRuleMap` with pd = 8).
///
/// Every pixel in row i uses map point i, so rows repeat across columns.
pub fn rule_map(map: &[(f64, f64)], width: usize) -> Array2<u8> {
    let mut rm = Array2::zeros((map.len() * width, 4));
    for (i, &(x, y)) in map.iter().enumerate() {
        let (ux, uy) = (x.abs() * MASK_255, y.abs() * MASK_255);
        let rules = [
            (ux % 8.0 + 1.0) as u8,
            (uy % 8.0 + 1.0) as u8,
            ((ux / 8.0).floor() as u64 % 8 + 1) as u8,
            ((uy / 8.0).floor() as u64 % 8 + 1) as u8,
        ];
        for j in 0..width {
            for (k, &rule) in rules.iter().enumerate() {
                rm[[i * width + j, k]] = rule;
            }
        }
    }
    rm
}

/// `int(Decimal(v))` under an 8-significant-digit, round-half-even context.
///
/// `v` must be finite and non-negative. Rounds the exact binary value of `v`
/// to 8 significant digits with integer arithmetic, then truncates.
fn decimal8_int(v: f64) -> u64 {
    if v < 0.99 {
        return 0; // cannot round up to 1 with 8 significant digits
    }
    if v.fract() == 0.0 && v < 1e8 {
        return v as u64; // fewer than 9 digits: exact
    }
    let digits = if v < 1.0 {
        0
    } else {
        (v.floor() as u64).to_string().len() as u32
    };
    if digits >= 8 {
        // fraction digits are rounded away entirely
        let whole = v.floor() as u64;
        let scale = 10u64.pow(digits - 8);
        let (q, r) = (whole / scale, whole % scale);
        let half = scale / 2;
        let frac_above_half = r > half || (r == half && (v.fract() > 0.0 || q % 2 == 1));
        let q = if scale > 1 && frac_above_half {
            q + 1
        } else {
            q
        };
        return q * scale;
    }
    // v = m * 2^-s exactly; keep (8 - digits) decimal places
    let bits = v.to_bits();
    let exp = ((bits >> 52) & 0x7ff) as i32 - 1075;
    let mantissa = u128::from((bits & ((1 << 52) - 1)) | (1 << 52));
    let shift = (-exp) as u32;
    let scaled = mantissa * 10u128.pow(8 - digits);
    let (mut q, r) = (scaled >> shift, scaled & ((1u128 << shift) - 1));
    let half = 1u128 << (shift - 1);
    if r > half || (r == half && q & 1 == 1) {
        q += 1;
    }
    (q / 10u128.pow(8 - digits)) as u64
}

/// First 8 bits of int(U * 2**7) as Python's `binaryEquivalent(U, 8)` gives them.
fn binary_equivalent(u: f64) -> u8 {
    let i = decimal8_int(u * 128.0);
    let len = 64 - i.leading_zeros();
    if len > 8 {
        (i >> (len - 8)) as u8
    } else {
        i as u8 // zero-padded to 8 bits
    }
}

/// DNA substitution map, 4 bases per pixel (`getDSMMap` with pd = 8).
///
/// Uses rule-map row (i - 1) * n + (j - 1), wrapping negatives like Python.
pub fn dsm_map(map: &[(f64, f64)], rm: &Array2<u8>, width: usize) -> Vec<u8> {
    let rows = rm.nrows() as i64;
    let mut dsm = Vec::with_capacity(map.len() * width * 4);
    for (i, &(x, y)) in map.iter().enumerate() {
        let bits = binary_equivalent(x.abs() * y.abs() * MASK_255);
        for j in 0..width {
            let idx = (i as i64 - 1) * width as i64 + (j as i64 - 1);
            let row = idx.rem_euclid(rows) as usize;
            for k in 0..4 {
                let pair = usize::from((bits >> (6 - 2 * k)) & 0b11);
                dsm.push(ENCODING[pair][usize::from(rm[[row, k]] - 1)]);
            }
        }
    }
    dsm
}

/// Derive all cipher inputs for an image of `height` x `width` (`build_params`).
pub fn derive(key: &str, height: usize, width: usize) -> Result<Params, String> {
    let bits: Vec<u8> = key
        .bytes()
        .map(|c| match c {
            b'0' => Ok(0),
            b'1' => Ok(1),
            _ => Err(format!("key must be binary, found {:?}", c as char)),
        })
        .collect::<Result<_, _>>()?;
    if bits.len() < MIN_KEY_BITS {
        return Err(format!("key must have at least {MIN_KEY_BITS} bits"));
    }
    if height == 0 || width == 0 {
        return Err("image must not be empty".into());
    }
    let (a, b, x0, y0) = initials(&bits);
    let mut maps = vec![chaotic_map(a, b, x0, y0, height)];
    for _ in 1..MAP_COUNT {
        let &(x, y) = maps.last().and_then(|m| m.last()).expect("height > 0");
        maps.push(chaotic_map(a, b, x, y, height));
    }
    let rm2 = rule_map(&maps[2], width);
    Ok(Params {
        iv: floor_iv(&maps[0]),
        rm1: rule_map(&maps[1], width),
        rm3: rule_map(&maps[4], width),
        rm4: rule_map(&maps[5], width),
        dsm: dsm_map(&maps[3], &rm2, width),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decimal8_rounds_half_even_then_truncates() {
        assert_eq!(decimal8_int(0.5), 0);
        assert_eq!(decimal8_int(12345.0), 12345);
        assert_eq!(decimal8_int(12345.678), 12345);
        assert_eq!(decimal8_int(12345.9999996), 12346); // rounds up at 8 digits
        assert_eq!(decimal8_int(12345.999), 12345);
        assert_eq!(decimal8_int(0.999999996), 1);
    }

    #[test]
    fn decimal8_matches_python_decimal_at_rounding_boundaries() {
        // (U as f64 bits, int(Decimal(U) * 128) with prec = 8), from Python
        let cases: [(u64, u64); 15] = [
            (0x40581cffef9db22d, 12345), // U*128 = 12345.9995
            (0x40581cffef9d9cb3, 12345), // U*128 = 12345.99949999
            (0x40581cffef9dc7a7, 12346), // U*128 = 12345.99950001
            (0x401f3ffffff94a03, 1000),  // U*128 = 999.99999995
            (0x401f3ffffff927a7, 1000),  // U*128 = 999.999999949
            (0x406fdffff7ced917, 32640), // U*128 = 32639.9995
            (0x406fdffff7a4e7ab, 32639), // U*128 = 32639.99949
            (0x3f7ffffffd50ce24, 1),     // U*128 = 0.999999995
            (0x3f7ffffffd430fb4, 0),     // U*128 = 0.9999999949
            (0x3f800000015798ee, 1),     // U*128 = 1.000000005
            (0x3ffffffffffaa19c, 256),   // U*128 = 255.99999999
            (0x3feffffffffaa19c, 128),   // U*128 = 127.999999995
            (0x3fe900000035afe5, 100),   // U*128 = 100.00000005
            (0x4053880010624dd3, 10000), // U*128 = 10000.0005
            (0x4053880010623859, 10000), // U*128 = 10000.00049999
        ];
        for (bits, expected) in cases {
            let u = f64::from_bits(bits);
            assert_eq!(decimal8_int(u * 128.0), expected, "U*128 = {}", u * 128.0);
        }
    }

    #[test]
    fn binary_equivalent_takes_leading_bits() {
        assert_eq!(binary_equivalent(1.0), 128); // int(128) = 0b10000000
        assert_eq!(binary_equivalent(2.0), 128); // int(256): first 8 of 9 bits
        assert_eq!(binary_equivalent(0.5), 64); // int(64) padded to 8 bits
    }

    #[test]
    fn derive_rejects_bad_keys() {
        assert!(derive("01", 4, 4).is_err());
        assert!(derive(&"2".repeat(256), 4, 4).is_err());
        assert!(derive(&"10".repeat(128), 4, 4).is_ok());
    }
}
