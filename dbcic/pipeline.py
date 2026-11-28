"""High-level encrypt/decrypt entry points built on the cipher classes.

Derives the IV, rule maps and substitution map from a binary key, then runs
the full encryption or decryption algorithm in pure Python, NumPy/Numba
(`numba_cipher`) or the Rust `dna_core` extension. Shared by the CLI, tests
and notebooks so the key schedule lives in one place.
"""

import secrets
from dataclasses import dataclass
from types import ModuleType
from typing import Literal

import numpy as np
from numpy.typing import NDArray

from dbcic.cryptosystem import Cryptosystem, Decryption, Encryption

KEY_BITS = 256
MIN_KEY_BITS = 240  # generateInitials reads the first 240 bits
MAP_COUNT = 6
BASE_CODES = {"A": 0, "C": 1, "G": 2, "T": 3}  # Rust's u8 encoding of DNA bases

Backend = Literal["python", "numba", "rust"]


@dataclass
class CipherParams:
    """Key-derived inputs of the algorithm: IV, rule maps and DSM."""

    IV: list
    rm1: list
    rm3: list
    rm4: list
    dsm: list


def generate_key() -> str:
    """Return a random binary key string of KEY_BITS bits."""
    return format(secrets.randbits(KEY_BITS), f"0{KEY_BITS}b")


def build_params(image: NDArray[np.uint8], key: str) -> CipherParams:
    """Derive the cipher parameters for `image` from a binary `key`.

    Raises ValueError when the key is shorter than MIN_KEY_BITS or not binary.
    """
    if len(key) < MIN_KEY_BITS or set(key) - {"0", "1"}:
        raise ValueError(f"Key must be a binary string of >= {MIN_KEY_BITS} bits.")
    system = Cryptosystem(image)
    a, b, x0, y0 = system.generateInitials(key)
    maps = [system.getChaoticMap(a, b, x0, y0)]
    for _ in range(
        MAP_COUNT - 1
    ):  # each map starts from the last point of the previous
        last_x, last_y = maps[-1][-1]
        maps.append(system.getChaoticMap(a, b, last_x, last_y))
    return CipherParams(
        IV=system.getfloorIV(8, maps[0]),
        rm1=system.getRuleMap(maps[1], 8),
        rm3=system.getRuleMap(maps[4], 8),
        rm4=system.getRuleMap(maps[5], 8),
        dsm=system.getDSMMap(maps[3], system.getRuleMap(maps[2], 8)),
    )


def load_rust() -> ModuleType:
    """Import the Rust extension, with a build hint if it is missing."""
    try:
        import dna_core
    except ImportError as err:
        raise ImportError("Rust backend not built; run `make rust-build`.") from err
    return dna_core


def rust_inputs(p: CipherParams) -> tuple[NDArray[np.uint8], ...]:
    """Convert CipherParams to the arrays dna_core.encrypt / decrypt take.

    IV values are already clamped to 255; DSM bases become u8 codes.
    """
    rule_maps = (np.asarray(rm, dtype=np.uint8) for rm in (p.rm1, p.rm3, p.rm4))
    dsm = np.fromiter((BASE_CODES[base] for base in p.dsm), dtype=np.uint8)
    return (np.asarray(p.IV, dtype=np.uint8), *rule_maps, dsm)


def rust_run(
    direction: Literal["encrypt", "decrypt"], image: NDArray[np.uint8], key: str
) -> NDArray[np.uint8]:
    """Run key setup and the cipher in Rust; raises ValueError for a bad key."""
    dna_core = load_rust()
    keys = dna_core.derive_keys(key, image.shape[0], image.shape[1])
    return getattr(dna_core, direction)(np.ascontiguousarray(image), *keys)


def numba_run(
    direction: Literal["encrypt", "decrypt"], image: NDArray[np.uint8], key: str
) -> NDArray[np.uint8]:
    """Run key setup and the cipher with the NumPy/Numba implementation."""
    from dbcic import numba_cipher

    keys = numba_cipher.derive_keys(key, image.shape[0], image.shape[1])
    return getattr(numba_cipher, direction)(image, *keys)


MIN_SIDE = 6  # ACM needs a prime below side / 2


def check_image(image: NDArray[np.uint8]) -> None:
    """Raise ValueError unless `image` is a square, even-sized BGR image.

    Only these shapes round-trip in the original algorithm: non-square
    images break inter-mixing and ACM, odd sides break spiral mixing.
    """
    if image.ndim != 3 or image.shape[2] != 3:
        raise ValueError(f"Expected a colour (BGR) image, got shape {image.shape}.")
    h, w = image.shape[:2]
    if h != w or h % 2 or h < MIN_SIDE:
        raise ValueError(
            f"Unsupported image size {h}x{w}: the cipher needs a square image "
            f"with an even side of at least {MIN_SIDE} pixels (e.g. 256x256)."
        )


def check_backend(backend: str) -> None:
    """Raise ValueError for an unknown backend name."""
    if backend not in ("python", "numba", "rust"):
        raise ValueError(f"Unknown backend {backend!r}; use python, numba or rust.")


def encrypt_image(
    image: NDArray[np.uint8], key: str, backend: Backend = "python"
) -> NDArray[np.uint8]:
    """Encrypt a BGR image with the binary `key`.

    All backends give identical ciphers; numba and rust also run key setup
    in their own implementation. Raises ValueError for unsupported shapes.
    """
    check_backend(backend)
    check_image(image)
    if backend == "rust":
        return rust_run("encrypt", image, key)
    if backend == "numba":
        return numba_run("encrypt", image, key)
    p = build_params(image, key)
    return Encryption(image).applyEncryption(image, p.IV, p.rm1, p.rm3, p.rm4, p.dsm)


def decrypt_image(
    cipher: NDArray[np.uint8], key: str, backend: Backend = "python"
) -> NDArray[np.uint8]:
    """Decrypt a BGR cipher image with the binary `key` used to encrypt it."""
    check_backend(backend)
    check_image(cipher)
    if backend == "rust":
        return rust_run("decrypt", cipher, key)
    if backend == "numba":
        return numba_run("decrypt", cipher, key)
    p = build_params(cipher, key)
    return Decryption(cipher).applyDecryption(cipher, p.IV, p.rm1, p.rm3, p.rm4, p.dsm)
