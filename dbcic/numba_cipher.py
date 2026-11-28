"""NumPy and Numba implementation of the cipher, the fair Python comparison.

Same steps and outputs as `cryptosystem.py` and the Rust `dna_core`
extension: element-wise steps use NumPy, sequential ones use Numba, all
single-threaded. ACM uses the shared-permutation idea of the Rust port.
"""

import math
from decimal import Decimal, getcontext

import numpy as np
from numba import njit
from numpy.typing import NDArray

from dbcic.cryptosystem import Decryption, Encryption

U8 = NDArray[np.uint8]
BASES = "ACGT"
PRIME = 257

# INV[x] = x^-1 mod 257 for x in 1..256 (Fermat), used by the inverse operator
INV = np.array([0] + [pow(x, PRIME - 2, PRIME) for x in range(1, PRIME)], np.int64)


def _tables() -> tuple[np.ndarray, ...]:
    """Build the DNA lookup tables from the Python class attributes."""
    enc = np.array(
        [
            [BASES.index(Encryption.EncodingRules[f"{bits:02b}"][r]) for r in range(8)]
            for bits in range(4)
        ],
        np.uint8,
    )

    def sub(prefix: str) -> np.ndarray:
        return np.array(
            [
                [
                    [
                        BASES.index(
                            getattr(Decryption, f"{prefix}{r + 1}")[BASES[d]][BASES[p]]
                        )
                        for p in range(4)
                    ]
                    for d in range(4)
                ]
                for r in range(8)
            ],
            np.uint8,
        )

    dec = np.array(
        [
            [int(getattr(Encryption, f"rule{r + 1}")[BASES[b]], 2) for b in range(4)]
            for r in range(8)
        ],
        np.uint8,
    )
    return enc, sub("srule"), sub("revrule"), dec


ENCODING, SUBSTITUTION, REV_SUBSTITUTION, DECODING = _tables()


# ── operator ────────────────────────────────────────────────────────────────


def apply_operator(a: U8, b: U8) -> U8:
    """Element-wise ⊗: ((a + 1) * (b + 1) % 257) - 1."""
    return ((a.astype(np.int32) + 1) * (b.astype(np.int32) + 1) % PRIME - 1).astype(
        np.uint8
    )


def apply_rev_operator(c: U8, b: U8) -> U8:
    """Element-wise inverse of ⊗ in its first argument."""
    return ((c.astype(np.int64) + 1) * INV[b.astype(np.int64) + 1] % PRIME - 1).astype(
        np.uint8
    )


@njit(cache=True)
def _op(a: int, b: int) -> int:
    return (a + 1) * (b + 1) % PRIME - 1


@njit(cache=True)
def _rev_op(c: int, b: int) -> int:
    return (c + 1) * INV[b + 1] % PRIME - 1


# ── steps 1 and 2: inter-channel mixing, mix rows ───────────────────────────


def inter_mix(r: U8, g: U8, b: U8) -> tuple[U8, U8, U8]:
    """Step 1: rd = r ⊗ (g ⊗ b), gd = g ⊗ (rd ⊗ b), bd = b ⊗ (rd ⊗ gd)."""
    rd = apply_operator(r, apply_operator(g, b))
    gd = apply_operator(g, apply_operator(rd, b))
    bd = apply_operator(b, apply_operator(rd, gd))
    return rd, gd, bd


def rev_inter_mix(rd: U8, gd: U8, bd: U8) -> tuple[U8, U8, U8]:
    """Reverse of step 1: recover b, then g, then r."""
    b = apply_rev_operator(bd, apply_operator(rd, gd))
    g = apply_rev_operator(gd, apply_operator(rd, b))
    r = apply_rev_operator(rd, apply_operator(g, b))
    return r, g, b


@njit(cache=True)
def mix_rows(image: U8, iv: U8) -> U8:
    """Step 2: chain ⊗ along each row, seeded by iv[row]."""
    out = image.copy()
    for i in range(image.shape[0]):
        prev = int(iv[i])
        for j in range(image.shape[1]):
            prev = _op(int(image[i, j]), prev)
            out[i, j] = prev
    return out


@njit(cache=True)
def rev_mix_rows(image: U8, iv: U8) -> U8:
    """Reverse of step 2: unmix each pixel with its left neighbour in the input."""
    out = image.copy()
    for i in range(image.shape[0]):
        out[i, 0] = _rev_op(int(image[i, 0]), int(iv[i]))
        for j in range(1, image.shape[1]):
            out[i, j] = _rev_op(int(image[i, j]), int(image[i, j - 1]))
    return out


# ── step 3: Arnold cat map as one permutation ───────────────────────────────


def _largest_prime_before(limit: int) -> int:
    """Largest prime below `limit` (same helper as Encryption)."""
    for num in range(limit - 1, 1, -1):
        if all(num % d for d in range(2, math.isqrt(num) + 1)):
            return num
    raise ValueError(f"no prime below {limit}")


def _geometry(m: int, n: int) -> tuple[int, int, list[tuple[int, int]]]:
    """Square side, repeat count k and square origins, as in applyACM_numba."""
    side = min(m, n)
    alpha = math.ceil(max(m, n) / side)
    extra = side - max(m, n) % side
    eta = math.floor(extra / (alpha - 1)) if alpha > 1 else math.floor(extra / alpha)
    k = _largest_prime_before(int(side / 2))
    x0 = y0 = 0
    origins = []
    for i in range(alpha):
        if x0 < 0 or y0 < 0 or x0 + side - 1 > m or y0 + side - 1 > n:
            raise ValueError(f"square {i} at ({x0}, {y0}) falls outside the image")
        origins.append((x0, y0))
        if i == alpha - 1:
            x0, y0 = (m - side, y0) if m > n else (x0, n - side)
        elif m > n:
            x0 = x0 + side - eta
        else:
            y0 = x0 + side - eta  # uses x0, as in the Python code
    return side, k, origins


@njit(cache=True)
def _one_pass(m: int, n: int, side: int, x0: int, y0: int, reverse: bool) -> np.ndarray:
    """Permutation applied by one pass of swaps over one square."""
    perm = np.arange(m * n)
    for step_a in range(side - 1):
        a = side - 2 - step_a if reverse else step_a
        for step_b in range(side - 1):
            b = side - 2 - step_b if reverse else step_b
            src = (x0 + a) * n + (y0 + b)
            dst = ((2 * a + b) % side) * n + (a + b) % side
            perm[src], perm[dst] = perm[dst], perm[src]
    return perm


def acm_permutation(m: int, n: int, reverse: bool = False) -> np.ndarray:
    """The whole ACM step as one gather permutation (k passes by squaring)."""
    side, k, origins = _geometry(m, n)
    total = np.arange(m * n)
    for x0, y0 in origins:
        base, square, power = (
            _one_pass(m, n, side, x0, y0, reverse),
            np.arange(m * n),
            k,
        )
        while power:
            if power & 1:
                square = square[base]
            power >>= 1
            if power:
                base = base[base]
        total = total[square]
    return total


def apply_acm(r: U8, g: U8, b: U8, reverse: bool = False) -> tuple[U8, U8, U8]:
    """Step 3 (or its reverse) on three planes with one shared permutation."""
    m, n = r.shape
    perm = acm_permutation(m, n, reverse)
    return tuple(c.reshape(-1)[perm].reshape(m, n) for c in (r, g, b))


# ── step 4: spiral mixing (literal port, Python indexing rules) ─────────────


@njit(cache=True)
def _wrap(k: int, size: int) -> int:
    if k < 0:
        k += size
    if k < 0 or k >= size:
        raise IndexError("spiral mixing index out of bounds")
    return k


@njit(cache=True)
def _at(m: np.ndarray, ti: int, tj: int, si: int, sj: int, reverse: bool) -> None:
    rows, cols = m.shape
    ti, tj, si, sj = _wrap(ti, rows), _wrap(tj, cols), _wrap(si, rows), _wrap(sj, cols)
    if reverse:
        m[ti, tj] = _rev_op(int(m[ti, tj]), int(m[si, sj]))
    else:
        m[ti, tj] = _op(int(m[ti, tj]), int(m[si, sj]))


@njit(cache=True)
def _spiral(mat: U8) -> U8:
    m = mat.copy()
    rows, cols = m.shape
    i = j = 0
    for i in range(rows):  # forward spiral row
        if i % 2 == 0:
            if i != 0:
                _at(m, i, 0, i - 1, 0, False)
            for j in range(1, cols):
                _at(m, i, j, i, j - 1, False)
            _at(m, i + 1, j, i, j, False)
        else:
            for j in range(cols - 2, -1, -1):
                _at(m, i, j, i, j + 1, False)
    for j in range(cols):  # forward spiral column
        if j % 2 == 0:
            if j != 0:
                _at(m, i, j, i, j - 1, False)
            for i in range(1, rows):
                _at(m, i, j, i - 1, j, False)
            _at(m, i, j + 1, i, j, False)
        else:
            for i in range(rows - 2, -1, -1):
                _at(m, i, j, i + 1, j, False)
    for i in range(rows - 1, -1, -1):  # backward spiral row
        if i % 2 == 0:
            for j in range(1, cols):
                _at(m, i, j, i, j - 1, False)
        else:
            if i != rows - 1:
                _at(m, i, j, i + 1, j, False)
            for j in range(cols - 1, 0, -1):
                _at(m, i, j - 1, i, j, False)
            _at(m, i - 1, j - 1, i, j - 1, False)
    for j in range(cols - 1, -1, -1):  # backward spiral column
        if j % 2 == 0:
            for i in range(1, rows):
                _at(m, i, j, i - 1, j, False)
        else:
            if j != cols - 1:
                _at(m, i, j, i, j + 1, False)
            for i in range(rows - 1, 0, -1):
                _at(m, i - 1, j, i, j, False)
            _at(m, i - 1, j - 1, i - 1, j, False)
    return m


@njit(cache=True)
def _rev_spiral(mat: U8) -> U8:
    m = mat.copy()
    rows, cols = m.shape
    i = j = 0
    for j in range(cols):  # reverse backward spiral column
        if j % 2 == 0:
            for i in range(rows - 1, 0, -1):
                _at(m, i, j, i - 1, j, True)
            if j < cols - 1:
                _at(m, i - 1, j, i - 1, j + 1, True)
        else:
            for i in range(rows - 1):
                _at(m, i, j, i + 1, j, True)
            if j < cols - 1:
                _at(m, i + 1, j, i + 1, j + 1, True)
    for i in range(rows):  # reverse backward spiral row
        if i % 2 == 0:
            for j in range(cols - 1, 0, -1):
                _at(m, i, j, i, j - 1, True)
            if i < rows - 1:
                _at(m, i, j - 1, i + 1, j - 1, True)
        else:
            for j in range(cols - 1):
                _at(m, i, j, i, j + 1, True)
            if i < rows - 1:
                _at(m, i, j + 1, i + 1, j + 1, True)
    for j in range(cols - 1, -1, -1):  # reverse forward spiral column
        if j % 2 == 0:
            for i in range(rows - 1, 0, -1):
                _at(m, i, j, i - 1, j, True)
            if j > 0:
                _at(m, i - 1, j, i - 1, j - 1, True)
        else:
            for i in range(rows - 1):
                _at(m, i, j, i + 1, j, True)
            if j > 0:
                _at(m, i + 1, j, i + 1, j - 1, True)
    for i in range(rows - 1, -1, -1):  # reverse forward spiral row
        if i % 2 == 0:
            for j in range(cols - 1, 0, -1):
                _at(m, i, j, i, j - 1, True)
            if i != 0:
                _at(m, i, j - 1, i - 1, j - 1, True)
        else:
            for j in range(cols - 1):
                _at(m, i, j, i, j + 1, True)
            if i != 0:
                _at(m, i, j + 1, i - 1, j + 1, True)
    return m


def spiral_mixing(mat: U8) -> U8:
    """Step 4; raises IndexError where the Python version does (odd sizes)."""
    if min(mat.shape) < 2:
        raise IndexError("spiral mixing needs at least 2 rows and 2 columns")
    return _spiral(np.ascontiguousarray(mat))


def rev_spiral_mixing(mat: U8) -> U8:
    """Reverse of step 4."""
    if min(mat.shape) < 2:
        raise IndexError("spiral mixing needs at least 2 rows and 2 columns")
    return _rev_spiral(np.ascontiguousarray(mat))


# ── steps 5 to 7: DNA encoding, substitution, decoding ──────────────────────


def dna_encode(channel: U8, rm: U8) -> U8:
    """Step 5: 4 bases per pixel (codes A=0, C=1, G=2, T=3), high bits first."""
    pairs = (channel.reshape(-1, 1) >> np.array([6, 4, 2, 0], np.uint8)) & 3
    return ENCODING[pairs, rm - 1]


def dna_substitute(bases: U8, dsm: U8, rm: U8, reverse: bool = False) -> U8:
    """Step 6 (or its reverse) keyed by the DNA substitution map."""
    table = REV_SUBSTITUTION if reverse else SUBSTITUTION
    return table[rm - 1, dsm.reshape(-1, 4), bases]


def dna_decode(bases: U8, rm: U8) -> U8:
    """Step 7: turn 4 bases per pixel back into one byte."""
    bits = DECODING[rm - 1, bases].astype(np.uint8)
    return (bits[:, 0] << 6) | (bits[:, 1] << 4) | (bits[:, 2] << 2) | bits[:, 3]


# ── key setup ───────────────────────────────────────────────────────────────


def _chaotic_maps(key: str, height: int) -> list[np.ndarray]:
    """Six chaotic maps of `height` points (math.tan/atan, as in Python)."""
    a, b, x, y = Encryption.generateInitials(None, key)
    maps = []
    for _ in range(6):
        points = np.empty((height, 2))
        for i in range(height):
            x, y = (
                math.atan((b / (10 * a * y)) + math.tan(a * math.pi * x)),
                math.atan((b / (a * x)) + math.tan(10 * a * math.pi * y)),
            )
            points[i] = x, y
        maps.append(points)
    return maps


def _rule_map(points: np.ndarray, width: int) -> U8:
    """Rule map, 4 rules per pixel; every pixel of row i uses point i."""
    ux, uy = np.abs(points[:, 0]) * 255.0, np.abs(points[:, 1]) * 255.0
    rules = np.stack(
        [
            ux % 8.0 + 1,
            uy % 8.0 + 1,
            np.floor(ux / 8.0) % 8 + 1,
            np.floor(uy / 8.0) % 8 + 1,
        ],
        axis=1,
    ).astype(np.uint8)
    return np.repeat(rules, width, axis=0)


def _dsm(points: np.ndarray, rm: U8, width: int) -> U8:
    """DNA substitution map; reads rule-map row (i-1)*n + (j-1), wrapping."""
    getcontext().prec = 8
    height = len(points)
    lead = np.empty(height, np.int64)
    for i, (x, y) in enumerate(points):
        value = int(Decimal(abs(x) * abs(y) * 255.0) * 128)
        lead[i] = value >> max(value.bit_length() - 8, 0)  # first 8 bits of bin()
    pairs = (lead[:, None] >> np.array([6, 4, 2, 0])) & 3
    rows = (np.arange(height)[:, None] - 1) * width + (np.arange(width)[None, :] - 1)
    rules = rm[rows.reshape(-1) % len(rm)] - 1  # (pixels, 4)
    pairs = np.repeat(pairs, width, axis=0)
    return ENCODING[pairs, rules].reshape(-1)


def derive_keys(key: str, height: int, width: int) -> tuple[U8, U8, U8, U8, U8]:
    """Key setup: (iv, rm1, rm3, rm4, dsm), equal to Python's build_params."""
    if len(key) < 240 or set(key) - {"0", "1"}:
        raise ValueError("Key must be a binary string of >= 240 bits.")
    maps = _chaotic_maps(key, height)
    iv = np.floor(np.abs(maps[0][:, 0]) * np.abs(maps[0][:, 1]) * 2147483647.0)
    iv = np.minimum(iv.astype(np.int64) % PRIME, 255).astype(np.uint8)
    rm1, rm2, rm3, rm4 = (_rule_map(maps[i], width) for i in (1, 2, 4, 5))
    return iv, rm1, rm3, rm4, _dsm(maps[3], rm2, width)


# ── whole image ─────────────────────────────────────────────────────────────


def encrypt(image: U8, iv: U8, rm1: U8, rm3: U8, rm4: U8, dsm: U8) -> U8:
    """Encrypt a BGR image with key-derived inputs (same as dna_core.encrypt)."""
    h, w = image.shape[:2]
    b, g, r = (np.ascontiguousarray(image[:, :, c]) for c in range(3))
    planes = [mix_rows(c, iv) for c in inter_mix(r, g, b)]
    out = []
    for c in apply_acm(*planes):
        bases = dna_substitute(dna_encode(spiral_mixing(c), rm1), dsm, rm3)
        out.append(dna_decode(bases, rm4).reshape(h, w))
    return np.dstack([out[2], out[1], out[0]])


def decrypt(cipher: U8, iv: U8, rm1: U8, rm3: U8, rm4: U8, dsm: U8) -> U8:
    """Decrypt a BGR cipher image (same as dna_core.decrypt)."""
    h, w = cipher.shape[:2]
    planes = []
    for c in (2, 1, 0):
        bases = dna_encode(np.ascontiguousarray(cipher[:, :, c]), rm4)
        bases = dna_substitute(bases, dsm, rm3, reverse=True)
        planes.append(rev_spiral_mixing(dna_decode(bases, rm1).reshape(h, w)))
    planes = [rev_mix_rows(c, iv) for c in apply_acm(*planes, reverse=True)]
    r, g, b = rev_inter_mix(*planes)
    return np.dstack([b, g, r])
