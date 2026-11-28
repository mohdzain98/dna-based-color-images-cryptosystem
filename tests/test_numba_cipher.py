"""Checks the NumPy/Numba cipher against Python and the saved baseline."""

from pathlib import Path

import numpy as np
import pytest

import dbcic.numba_cipher as nc
from dbcic.cryptosystem import Decryption, Encryption
from dbcic.pipeline import build_params, decrypt_image, encrypt_image, rust_inputs
from tests.conftest import KEY

BASELINE = Path(__file__).resolve().parents[1] / "baseline"
NPZ_FILES = sorted(BASELINE.glob("*.npz"))


def codes(bases: np.ndarray) -> np.ndarray:
    """Base letters as u8 codes (A=0, C=1, G=2, T=3)."""
    return np.searchsorted(np.array(list("ACGT")), bases).astype(np.uint8)


def planes_of(z: dict, key: str) -> list[np.ndarray]:
    """Split a saved (3, h, w) step output into contiguous uint8 planes."""
    return [np.ascontiguousarray(c, dtype=np.uint8) for c in z[key]]


@pytest.fixture(params=NPZ_FILES, ids=lambda p: p.stem)
def baseline(request: pytest.FixtureRequest) -> dict:
    """One saved baseline image with all its step outputs."""
    with np.load(request.param) as z:
        return {k: z[k] for k in z.files}


@pytest.mark.skipif(not NPZ_FILES, reason="no baseline/*.npz (run `make baseline`)")
def test_every_step_matches_baseline(baseline: dict) -> None:
    """Each forward and reverse step reproduces the saved Python output."""
    z = baseline

    def planes(key: str) -> list[np.ndarray]:
        return planes_of(z, key)

    iv, dsm = z["iv"].astype(np.uint8), codes(z["dsm"])
    rm1, rm3, rm4 = (z[k].astype(np.uint8) for k in ("rm1", "rm3", "rm4"))
    b, g, r = (np.ascontiguousarray(z["image"][:, :, c]) for c in range(3))
    enc, sub = codes(z["5_encoding"]), codes(z["6_substitution"])

    assert np.array_equal(np.stack(nc.inter_mix(r, g, b)), z["1_intermix"])
    assert np.array_equal(
        np.stack([nc.mix_rows(c, iv) for c in planes("1_intermix")]), z["2_mixrows"]
    )
    assert np.array_equal(np.stack(nc.apply_acm(*planes("2_mixrows"))), z["3_acm"])
    assert np.array_equal(
        np.stack([nc.spiral_mixing(c) for c in planes("3_acm")]), z["4_spiral"]
    )
    assert np.array_equal(
        np.stack([nc.dna_encode(c, rm1) for c in planes("4_spiral")]), enc
    )
    assert np.array_equal(np.stack([nc.dna_substitute(e, dsm, rm3) for e in enc]), sub)
    assert np.array_equal(
        np.stack([nc.dna_decode(s, rm4) for s in sub]), z["7_decoding"]
    )

    assert np.array_equal(
        np.stack([nc.dna_substitute(s, dsm, rm3, reverse=True) for s in sub]), enc
    )
    assert np.array_equal(
        np.stack([nc.rev_spiral_mixing(c) for c in planes("4_spiral")]), z["3_acm"]
    )
    assert np.array_equal(
        np.stack(nc.apply_acm(*planes("3_acm"), reverse=True)), z["2_mixrows"]
    )
    assert np.array_equal(
        np.stack([nc.rev_mix_rows(c, iv) for c in planes("2_mixrows")]), z["1_intermix"]
    )
    assert np.array_equal(
        np.stack(nc.rev_inter_mix(*planes("1_intermix"))), np.stack([r, g, b])
    )


@pytest.mark.skipif(not NPZ_FILES, reason="no baseline/*.npz (run `make baseline`)")
def test_key_setup_and_full_cipher_match_baseline(baseline: dict) -> None:
    """derive_keys, encrypt and decrypt reproduce the baseline end to end."""
    h, w = baseline["image"].shape[:2]
    keys = nc.derive_keys("10" * 128, h, w)  # key used by capture_baseline.py
    expected = (
        baseline["iv"],
        baseline["rm1"],
        baseline["rm3"],
        baseline["rm4"],
        codes(baseline["dsm"]),
    )
    for value, want in zip(keys, expected, strict=True):
        assert np.array_equal(value, want)
    assert np.array_equal(nc.encrypt(baseline["image"], *keys), baseline["cipher"])
    assert np.array_equal(nc.decrypt(baseline["cipher"], *keys), baseline["image"])


@pytest.mark.parametrize("seed", range(6))
def test_key_setup_matches_python_on_random_keys(seed: int) -> None:
    """derive_keys equals build_params for random keys and shapes."""
    rng = np.random.default_rng(seed)
    h, w = [(16, 16), (24, 40), (40, 24)][seed % 3]
    key = "".join(rng.choice(["0", "1"], 256))
    expected = rust_inputs(build_params(np.zeros((h, w, 3), np.uint8), key))
    for value, want in zip(nc.derive_keys(key, h, w), expected, strict=True):
        assert np.array_equal(value, want)


@pytest.mark.parametrize("shape", [(8, 8), (6, 10), (10, 6), (7, 8), (8, 7)])
def test_spiral_matches_python_on_any_shape(
    image: np.ndarray, shape: tuple[int, int]
) -> None:
    """Spiral mixing and its reverse equal Python, IndexError included."""
    mat = np.random.default_rng(sum(shape)).integers(0, 256, shape, dtype=np.uint8)
    for fast, slow in (
        (nc.spiral_mixing, Encryption(image).SpiralMixing),
        (nc.rev_spiral_mixing, Decryption(image).rSpiralMixing),
    ):
        try:
            expected = slow(mat)
        except IndexError:
            with pytest.raises(IndexError):
                fast(mat)
            continue
        assert np.array_equal(fast(mat), expected)


@pytest.mark.parametrize("shape", [(64, 64), (64, 96), (96, 64)])
def test_acm_matches_numba_swap_loop(shape: tuple[int, int]) -> None:
    """The permutation ACM equals the original Numba swap loop, both ways."""
    planes = list(
        np.random.default_rng(sum(shape)).integers(0, 256, (3, *shape), dtype=np.uint8)
    )
    image = np.zeros((*shape, 3), np.uint8)
    assert np.array_equal(
        np.stack(nc.apply_acm(*planes)),
        np.stack(Encryption(image).applyACM_numba(*planes)),
    )
    expected = Decryption(image).applyRevACM_numba(*planes)
    assert np.array_equal(
        np.stack(nc.apply_acm(*planes, reverse=True)), np.stack(expected)
    )


def test_pipeline_numba_backend_round_trip(image: np.ndarray) -> None:
    """backend='numba' gives the Python cipher and decrypts it back."""
    cipher = encrypt_image(image, KEY, backend="numba")
    assert np.array_equal(cipher, encrypt_image(image, KEY))
    assert np.array_equal(decrypt_image(cipher, KEY, backend="numba"), image)
