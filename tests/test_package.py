"""Package-level checks: backends agree, stages match, shapes, CLI and entry point."""

import shutil
import subprocess
from pathlib import Path

import cv2
import numpy as np
import pytest

from dbcic.__main__ import main
from dbcic.pipeline import decrypt_image, encrypt_image
from dbcic.stages import run_stages
from tests.conftest import KEY

pytest.importorskip("dna_core", reason="run `make package` or `make rust-build` first")


def random_image(side: int, seed: int = 0) -> np.ndarray:
    """A deterministic random BGR image of side x side pixels."""
    return np.random.default_rng(seed).integers(0, 256, (side, side, 3), dtype=np.uint8)


BACKENDS = ("python", "numba", "rust")


@pytest.mark.parametrize("side", [6, 8, 16, 32, 64])
def test_backends_are_byte_identical_and_interoperable(side: int) -> None:
    """All backends give the same cipher and decrypt each other's ciphers."""
    image = random_image(side, seed=side)
    ciphers = {b: encrypt_image(image, KEY, backend=b) for b in BACKENDS}
    for cipher in ciphers.values():
        assert cipher.dtype == np.uint8
        assert cipher.tobytes() == ciphers["python"].tobytes()
    for made_by in BACKENDS:
        for decrypted_by in BACKENDS:
            plain = decrypt_image(ciphers[made_by], KEY, backend=decrypted_by)
            assert np.array_equal(plain, image), f"{made_by} -> {decrypted_by}"


@pytest.mark.parametrize("side", [6, 16, 32])
@pytest.mark.parametrize("backend", BACKENDS)
def test_stage_runs_equal_the_library_calls(side: int, backend: str) -> None:
    """The step-by-step runs behind the progress bar give the same bytes."""
    image = random_image(side, seed=side + 1)
    cipher = encrypt_image(image, KEY, backend=backend)
    assert run_stages("encrypt", image, KEY, backend).tobytes() == cipher.tobytes()
    assert np.array_equal(run_stages("decrypt", cipher, KEY, backend), image)


@pytest.mark.parametrize(
    "shape",
    [(16, 24, 3), (24, 16, 3), (15, 15, 3), (4, 4, 3), (16, 16), (16, 16, 4)],
    ids=["wide", "tall", "odd", "too-small", "grayscale", "four-channel"],
)
@pytest.mark.parametrize("backend", ["rust", "python", "numba"])
def test_unsupported_shapes_are_rejected(shape: tuple[int, ...], backend: str) -> None:
    """Every backend raises the same clear ValueError for unsupported shapes."""
    image = np.zeros(shape, np.uint8)
    for run in (encrypt_image, decrypt_image):
        with pytest.raises(ValueError, match="Unsupported image size|colour"):
            run(image, KEY, backend=backend)


def test_cli_default_is_python_and_all_backends_match(tmp_path: Path) -> None:
    """With no --backend the CLI uses Python; numba and rust write the same file."""
    src = tmp_path / "plain.png"
    cv2.imwrite(str(src), random_image(32))
    key = tmp_path / "k.key"
    key.write_text(KEY)
    base = ["encrypt", str(src), "-k", str(key), "--no-progress"]
    default_out = tmp_path / "default.png"
    assert main([*base, "-o", str(default_out)]) == 0
    expected = encrypt_image(random_image(32), KEY, backend="python")
    assert np.array_equal(cv2.imread(str(default_out)), expected)
    for backend in ("numba", "rust"):
        out = tmp_path / f"{backend}.png"
        assert main([*base, "-o", str(out), "-b", backend]) == 0
        assert out.read_bytes() == default_out.read_bytes()


def test_help_shows_full_commands(capsys: pytest.CaptureFixture) -> None:
    """--help lists the backends and complete example commands."""
    for argv in (["--help"], ["encrypt", "--help"], ["decrypt", "--help"]):
        with pytest.raises(SystemExit) as exit_info:
            main(argv)
        assert exit_info.value.code == 0
    out = capsys.readouterr().out
    assert (
        "dbcic encrypt images/fruits.jpg  -o cipher.png  -k my.key  --backend rust"
        in out
    )
    assert "numba    NumPy/Numba, no Rust needed" in out
    assert "{python,numba,rust}" in out
    root_help = out.split("usage: dbcic encrypt")[0]  # first block is `dbcic --help`
    for option in (
        "--output PATH",
        "--key-file PATH",
        "--backend",
        "--no-progress",
        "--verbose",
    ):
        assert option in root_help


def test_cli_rejects_unsupported_shape_without_writing_a_key(tmp_path: Path) -> None:
    """A non-square image fails with exit code 1 and no key file is created."""
    src = tmp_path / "wide.png"
    cv2.imwrite(str(src), np.zeros((16, 24, 3), np.uint8))
    out = tmp_path / "wide_cipher.png"
    assert main(["encrypt", str(src), "-o", str(out)]) == 1
    assert not out.exists() and not out.with_suffix(".key").exists()


@pytest.mark.skipif(shutil.which("dbcic") is None, reason="run `make package` first")
def test_installed_entry_point_runs(tmp_path: Path) -> None:
    """The `dbcic` console script is installed and round-trips an image."""
    src, cipher, back = (tmp_path / n for n in ("p.png", "c.png", "b.png"))
    cv2.imwrite(str(src), random_image(16))

    def run(*args: str) -> subprocess.CompletedProcess:
        return subprocess.run(["dbcic", *args], capture_output=True, text=True)

    assert run("encrypt", str(src), "-o", str(cipher)).returncode == 0
    assert (
        run(
            "decrypt",
            str(cipher),
            "-k",
            str(cipher.with_suffix(".key")),
            "-o",
            str(back),
        ).returncode
        == 0
    )
    assert np.array_equal(cv2.imread(str(back)), cv2.imread(str(src)))
