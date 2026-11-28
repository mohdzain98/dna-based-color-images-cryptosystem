"""Checks the Rust `dna_core` extension against Python and the saved baseline.

Each ported step is fed the saved Python output of the previous step, so a
mismatch points at one function. Tests skip until `make rust-build` has run,
the function exists, or the local baseline/*.npz files are present.
"""

from pathlib import Path

import cv2
import numpy as np
import pytest

from dbcic.cryptosystem import Decryption, Encryption

dna_core = pytest.importorskip("dna_core", reason="run `make rust-build` first")

BASELINE = Path(__file__).resolve().parents[1] / "baseline"
NPZ_FILES = sorted(BASELINE.glob("*.npz"))


def require(name: str) -> None:
    """Skip the test until the Rust function `name` has been ported."""
    if not hasattr(dna_core, name):
        pytest.skip(f"dna_core.{name} not ported yet")


@pytest.fixture(params=NPZ_FILES, ids=lambda p: p.stem)
def baseline(request: pytest.FixtureRequest) -> dict[str, np.ndarray]:
    """Load one saved baseline image with all its step outputs."""
    with np.load(request.param) as z:
        return {k: z[k] for k in z.files}


def codes(bases: np.ndarray) -> np.ndarray:
    """Convert saved base letters to the u8 codes Rust uses: A=0, C=1, G=2, T=3."""
    return np.searchsorted(np.array(list("ACGT")), bases).astype(np.uint8)


def rule_map(table: np.ndarray) -> np.ndarray:
    """Saved rule map (values 1 to 8) as a contiguous u8 array."""
    return np.ascontiguousarray(table, dtype=np.uint8)


def channels(stack: np.ndarray) -> list[np.ndarray]:
    """Split a saved (3, h, w) step output into contiguous uint8 planes."""
    return [np.ascontiguousarray(c, dtype=np.uint8) for c in stack]


def test_apply_operator_matches_python(image: np.ndarray) -> None:
    """The Rust operator equals Encryption.applyOperator on square inputs."""
    rng = np.random.default_rng(1)
    a, b = rng.integers(0, 256, (2, 32, 32), dtype=np.uint8)
    expected = Encryption(image).applyOperator(a, b)
    assert np.array_equal(dna_core.apply_operator(a, b), expected)


def decryption(image: np.ndarray) -> Decryption:
    """A Python Decryption object to compare the reverse steps against."""
    return Decryption(image)


def test_apply_rev_operator_matches_python_and_inverts(image: np.ndarray) -> None:
    """The Rust inverse equals Decryption.applyRevOpr and undoes the operator."""
    require("apply_rev_operator")
    rng = np.random.default_rng(2)
    a, b = rng.integers(0, 256, (2, 32, 32), dtype=np.uint8)
    c = dna_core.apply_operator(a, b)
    expected = decryption(image).applyRevOpr(c, b)
    assert np.array_equal(dna_core.apply_rev_operator(c, b), expected)
    assert np.array_equal(dna_core.apply_rev_operator(c, b), a)


def test_apply_operator_rejects_shape_mismatch() -> None:
    """Different shapes raise ValueError instead of reading out of bounds."""
    with pytest.raises(ValueError):
        dna_core.apply_operator(np.zeros((2, 2), np.uint8), np.zeros((2, 3), np.uint8))


@pytest.mark.skipif(not NPZ_FILES, reason="no baseline/*.npz (run `make baseline`)")
class TestAgainstBaseline:
    """Phase 1 to 5 contracts: one test per ported step."""

    def test_inter_mix(self, baseline: dict) -> None:
        """inter_mix(r, g, b) -> (rd, gd, bd) matches 1_intermix."""
        require("inter_mix")
        b, g, r = (np.ascontiguousarray(c) for c in cv2.split(baseline["image"]))
        got = dna_core.inter_mix(r, g, b)
        assert np.array_equal(np.stack(got), baseline["1_intermix"])

    def test_mix_rows(self, baseline: dict) -> None:
        """mix_rows(channel, iv) matches 2_mixrows for each channel."""
        require("mix_rows")
        iv = baseline["iv"].astype(np.uint8)  # values are clamped to 255
        got = [dna_core.mix_rows(c, iv) for c in channels(baseline["1_intermix"])]
        assert np.array_equal(np.stack(got), baseline["2_mixrows"])

    def test_apply_acm(self, baseline: dict) -> None:
        """apply_acm(r, g, b) -> (r, g, b) matches 3_acm (optional phase 5)."""
        require("apply_acm")
        got = dna_core.apply_acm(*channels(baseline["2_mixrows"]))
        assert np.array_equal(np.stack(got), baseline["3_acm"])

    def test_spiral_mixing(self, baseline: dict) -> None:
        """spiral_mixing(channel) matches 4_spiral for each channel."""
        require("spiral_mixing")
        got = [dna_core.spiral_mixing(c) for c in channels(baseline["3_acm"])]
        assert np.array_equal(np.stack(got), baseline["4_spiral"])

    def test_dna_encode(self, baseline: dict) -> None:
        """dna_encode(channel, rm1) matches 5_encoding as base codes."""
        require("dna_encode")
        rm1 = rule_map(baseline["rm1"])
        got = [dna_core.dna_encode(c, rm1) for c in channels(baseline["4_spiral"])]
        assert np.array_equal(np.stack(got), codes(baseline["5_encoding"]))

    def test_dna_substitute(self, baseline: dict) -> None:
        """dna_substitute(encoded, dsm, rm3) matches 6_substitution."""
        require("dna_substitute")
        dsm, rm3 = codes(baseline["dsm"]), rule_map(baseline["rm3"])
        encoded = codes(baseline["5_encoding"])
        got = [dna_core.dna_substitute(e, dsm, rm3) for e in encoded]
        assert np.array_equal(np.stack(got), codes(baseline["6_substitution"]))

    def test_dna_decode(self, baseline: dict) -> None:
        """dna_decode(bases, rm4) matches 7_decoding and rebuilds the cipher."""
        require("dna_decode")
        rm4 = rule_map(baseline["rm4"])
        got = np.stack(
            [dna_core.dna_decode(s, rm4) for s in codes(baseline["6_substitution"])]
        )
        assert np.array_equal(got, baseline["7_decoding"])
        h, w = baseline["image"].shape[:2]
        r, g, b = got.reshape(3, h, w)
        assert np.array_equal(np.dstack([b, g, r]), baseline["cipher"])


@pytest.mark.parametrize("shape", [(8, 8), (6, 10), (10, 6), (7, 8), (8, 7), (7, 7)])
def test_spiral_mixing_matches_python_on_any_shape(
    image: np.ndarray, shape: tuple[int, int]
) -> None:
    """Rust spiral mixing equals Python's, including where Python raises IndexError."""
    require("spiral_mixing")
    mat = np.random.default_rng(sum(shape)).integers(0, 256, shape, dtype=np.uint8)
    try:
        expected = Encryption(image).SpiralMixing(mat)
    except IndexError:
        with pytest.raises(IndexError):
            dna_core.spiral_mixing(mat)
        return
    assert np.array_equal(dna_core.spiral_mixing(mat), expected)


@pytest.mark.skipif(not NPZ_FILES, reason="no baseline/*.npz (run `make baseline`)")
class TestReverseAgainstBaseline:
    """Reverse steps: each must undo its forward step and match Python."""

    def test_dna_rev_substitute(self, image: np.ndarray, baseline: dict) -> None:
        """Undoes 6_substitution back to 5_encoding; matches rSubstitution."""
        require("dna_rev_substitute")
        dsm, rm3 = codes(baseline["dsm"]), rule_map(baseline["rm3"])
        subst = codes(baseline["6_substitution"])
        got = np.stack([dna_core.dna_rev_substitute(s, dsm, rm3) for s in subst])
        assert np.array_equal(got, codes(baseline["5_encoding"]))
        head = baseline["6_substitution"][0][:256]  # Python is slow; check a slice
        expected = decryption(image).rSubstitution(
            head, baseline["dsm"], baseline["rm3"]
        )
        assert np.array_equal(got[0][:256], codes(np.array(expected)))

    def test_rev_spiral_mixing(self, baseline: dict) -> None:
        """rev_spiral_mixing undoes 4_spiral back to 3_acm."""
        require("rev_spiral_mixing")
        got = [dna_core.rev_spiral_mixing(c) for c in channels(baseline["4_spiral"])]
        assert np.array_equal(np.stack(got), baseline["3_acm"])

    def test_rev_apply_acm(self, baseline: dict) -> None:
        """rev_apply_acm undoes 3_acm back to 2_mixrows."""
        require("rev_apply_acm")
        got = dna_core.rev_apply_acm(*channels(baseline["3_acm"]))
        assert np.array_equal(np.stack(got), baseline["2_mixrows"])

    def test_rev_mix_rows(self, baseline: dict) -> None:
        """rev_mix_rows undoes 2_mixrows to 1_intermix; matches rmixRow."""
        require("rev_mix_rows")
        iv = baseline["iv"].astype(np.uint8)
        mixed = channels(baseline["2_mixrows"])
        got = [dna_core.rev_mix_rows(c, iv) for c in mixed]
        assert np.array_equal(np.stack(got), baseline["1_intermix"])
        d = Decryption(baseline["image"])
        assert np.array_equal(got[0], d.rmixRow(mixed[0], list(baseline["iv"])))

    def test_rev_inter_mix(self, baseline: dict) -> None:
        """rev_inter_mix undoes 1_intermix to the image; matches revInterMix."""
        require("rev_inter_mix")
        mixed = channels(baseline["1_intermix"])
        got = dna_core.rev_inter_mix(*mixed)
        b, g, r = cv2.split(baseline["image"])
        assert np.array_equal(np.stack(got), np.stack([r, g, b]))
        crop = [np.ascontiguousarray(c[:64, :64]) for c in mixed]  # Python is slow
        expected = Decryption(baseline["image"]).revInterMix(*crop)
        assert np.array_equal(
            np.stack(dna_core.rev_inter_mix(*crop)), np.stack(expected)
        )


@pytest.mark.parametrize("shape", [(8, 8), (6, 10), (10, 6), (7, 8), (8, 7), (7, 7)])
def test_rev_spiral_mixing_matches_python_on_any_shape(
    image: np.ndarray, shape: tuple[int, int]
) -> None:
    """Rust reverse spiral equals Decryption.rSpiralMixing on any shape."""
    require("rev_spiral_mixing")
    mat = np.random.default_rng(sum(shape) + 1).integers(0, 256, shape, dtype=np.uint8)
    try:
        expected = decryption(image).rSpiralMixing(mat)
    except IndexError:
        with pytest.raises(IndexError):
            dna_core.rev_spiral_mixing(mat)
        return
    assert np.array_equal(dna_core.rev_spiral_mixing(mat), expected)


@pytest.mark.skipif(not NPZ_FILES, reason="no baseline/*.npz (run `make baseline`)")
def test_rust_decryption_chain_recovers_image(baseline: dict) -> None:
    """The Rust reverse steps alone decrypt the baseline cipher."""
    for name in (
        "dna_encode",
        "dna_rev_substitute",
        "dna_decode",
        "rev_spiral_mixing",
        "rev_apply_acm",
        "rev_mix_rows",
        "rev_inter_mix",
    ):
        require(name)
    image, cipher = baseline["image"], baseline["cipher"]
    h, w = image.shape[:2]
    rm1, rm3, rm4 = (rule_map(baseline[k]) for k in ("rm1", "rm3", "rm4"))
    dsm, iv = codes(baseline["dsm"]), baseline["iv"].astype(np.uint8)

    b, g, r = (np.ascontiguousarray(c) for c in cv2.split(cipher))
    planes = []
    for c in (r, g, b):
        bases = dna_core.dna_encode(c, rm4)
        bases = dna_core.dna_rev_substitute(bases, dsm, rm3)
        planes.append(dna_core.dna_decode(bases, rm1).reshape(h, w))
    planes = [dna_core.rev_spiral_mixing(p) for p in planes]
    planes = dna_core.rev_apply_acm(*planes)
    planes = [dna_core.rev_mix_rows(p, iv) for p in planes]
    rr, gg, bb = dna_core.rev_inter_mix(*planes)
    assert np.array_equal(cv2.merge((bb, gg, rr)), image)


@pytest.mark.parametrize("shape", [(64, 64), (64, 96), (96, 64), (40, 100)])
def test_acm_matches_python_on_any_shape(shape: tuple[int, int]) -> None:
    """Rust forward and reverse ACM equal the Numba versions, even where the
    Python reverse does not undo the forward (non-square images)."""
    require("apply_acm")
    require("rev_apply_acm")
    rng = np.random.default_rng(sum(shape))
    planes = list(rng.integers(0, 256, (3, *shape), dtype=np.uint8))
    image = np.zeros((*shape, 3), np.uint8)
    expected = Encryption(image).applyACM_numba(*planes)
    assert np.array_equal(np.stack(dna_core.apply_acm(*planes)), np.stack(expected))
    expected_rev = Decryption(image).applyRevACM_numba(*planes)
    got_rev = dna_core.rev_apply_acm(*planes)
    assert np.array_equal(np.stack(got_rev), np.stack(expected_rev))


def rust_keys(baseline: dict) -> tuple[np.ndarray, ...]:
    """Key-derived inputs in the form dna_core.encrypt / decrypt take."""
    rm1, rm3, rm4 = (rule_map(baseline[k]) for k in ("rm1", "rm3", "rm4"))
    return baseline["iv"].astype(np.uint8), rm1, rm3, rm4, codes(baseline["dsm"])


@pytest.mark.skipif(not NPZ_FILES, reason="no baseline/*.npz (run `make baseline`)")
def test_rust_encrypt_matches_baseline_cipher(baseline: dict) -> None:
    """One dna_core.encrypt call reproduces the saved Python cipher."""
    require("encrypt")
    got = dna_core.encrypt(baseline["image"], *rust_keys(baseline))
    assert np.array_equal(got, baseline["cipher"])


@pytest.mark.skipif(not NPZ_FILES, reason="no baseline/*.npz (run `make baseline`)")
def test_rust_decrypt_recovers_image(baseline: dict) -> None:
    """One dna_core.decrypt call turns the saved cipher back into the image."""
    require("decrypt")
    got = dna_core.decrypt(baseline["cipher"], *rust_keys(baseline))
    assert np.array_equal(got, baseline["image"])


def test_rust_encrypt_rejects_wrong_channel_count() -> None:
    """A grayscale-shaped input is rejected instead of misread."""
    require("encrypt")
    image = np.zeros((16, 16, 1), np.uint8)
    rm = np.ones((256, 4), np.uint8)
    with pytest.raises(ValueError):
        dna_core.encrypt(
            image, np.zeros(16, np.uint8), rm, rm, rm, np.zeros(1024, np.uint8)
        )


def test_pipeline_rust_backend_matches_python(image: np.ndarray) -> None:
    """encrypt_image/decrypt_image give identical results on both backends."""
    require("encrypt")
    from dbcic.pipeline import decrypt_image, encrypt_image
    from tests.conftest import KEY

    cipher = encrypt_image(image, KEY, backend="rust")
    assert np.array_equal(cipher, encrypt_image(image, KEY))
    assert np.array_equal(decrypt_image(cipher, KEY, backend="rust"), image)


def test_cli_rust_backend_round_trip(tmp_path: Path, image: np.ndarray) -> None:
    """The CLI encrypts with --backend rust and decrypts with Python."""
    require("encrypt")
    from dbcic.__main__ import main

    src, cipher, restored = (tmp_path / n for n in ("p.png", "c.png", "r.png"))
    cv2.imwrite(str(src), image)
    assert main(["encrypt", str(src), "-o", str(cipher), "-b", "rust"]) == 0
    key = cipher.with_suffix(".key")
    args = ["decrypt", str(cipher), "-k", str(key), "-o", str(restored)]
    assert main([*args, "-b", "python"]) == 0
    assert np.array_equal(cv2.imread(str(restored)), image)


@pytest.mark.skipif(not NPZ_FILES, reason="no baseline/*.npz (run `make baseline`)")
def test_derive_keys_matches_baseline(baseline: dict) -> None:
    """Rust key setup gives the saved IV, rule maps and DSM for the baseline key."""
    require("derive_keys")
    h, w = baseline["image"].shape[:2]
    got = dna_core.derive_keys("10" * 128, h, w)  # key used by capture_baseline.py
    for name, value, expected in zip(
        ("iv", "rm1", "rm3", "rm4", "dsm"), got, rust_keys(baseline), strict=True
    ):
        assert np.array_equal(value, expected), name


@pytest.mark.parametrize("seed", range(12))
def test_derive_keys_matches_python_on_random_keys(seed: int) -> None:
    """Rust key setup equals Python's build_params for random keys and shapes."""
    require("derive_keys")
    from dbcic.pipeline import build_params, rust_inputs

    rng = np.random.default_rng(seed)
    h, w = [(16, 16), (24, 40), (40, 24)][seed % 3]
    key = "".join(rng.choice(["0", "1"], 256))
    expected = rust_inputs(build_params(np.zeros((h, w, 3), np.uint8), key))
    for value, want in zip(dna_core.derive_keys(key, h, w), expected, strict=True):
        assert np.array_equal(value, want)


@pytest.mark.parametrize("key", ["", "1010", "2" * 256])
def test_derive_keys_rejects_bad_keys(key: str) -> None:
    """Short or non-binary keys raise ValueError, as in Python."""
    require("derive_keys")
    with pytest.raises(ValueError):
        dna_core.derive_keys(key, 16, 16)
