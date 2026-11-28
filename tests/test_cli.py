"""End-to-end test of the command line interface."""

from pathlib import Path

import cv2
import numpy as np
import pytest

from dbcic.__main__ import main


def test_cli_encrypt_then_decrypt(tmp_path: Path, image: np.ndarray) -> None:
    """encrypt writes a cipher and key; decrypt restores the original image."""
    src = tmp_path / "plain.png"
    cv2.imwrite(str(src), image)
    cipher = tmp_path / "plain_cipher.png"

    assert main(["encrypt", str(src), "-o", str(cipher), "-b", "python"]) == 0
    key_file = cipher.with_suffix(".key")
    assert key_file.exists()

    restored = tmp_path / "restored.png"
    args = ["decrypt", str(cipher), "-k", str(key_file), "-o", str(restored)]
    assert main([*args, "-b", "python"]) == 0
    assert np.array_equal(cv2.imread(str(restored)), image)


def test_cli_decrypt_requires_key(tmp_path: Path, image: np.ndarray) -> None:
    """decrypt without --key-file fails."""
    src = tmp_path / "c.png"
    cv2.imwrite(str(src), image)
    assert main(["decrypt", str(src)]) == 1


def test_cli_missing_image(tmp_path: Path) -> None:
    """A nonexistent image path returns a non-zero exit code."""
    assert main(["encrypt", str(tmp_path / "nope.png")]) == 1


def encrypt_args(tmp_path: Path, image: np.ndarray, *extra: str) -> list[str]:
    """CLI args to encrypt `image` written to tmp_path, without a progress bar."""
    src = tmp_path / "plain.png"
    cv2.imwrite(str(src), image)
    return ["encrypt", str(src), "--no-progress", *extra]


def error_text(capsys: pytest.CaptureFixture) -> str:
    """Captured stderr with rich's panel borders and line breaks flattened."""
    err = capsys.readouterr().err
    return " ".join(err.replace("│", " ").split())


def test_encrypt_creates_a_missing_key_file(tmp_path: Path, image: np.ndarray) -> None:
    """-k with a new path generates a key there; a second run reuses it."""
    key = tmp_path / "my.key"
    first, second = tmp_path / "a.png", tmp_path / "b.png"
    assert (
        main(
            encrypt_args(
                tmp_path, image, "-k", str(key), "-o", str(first), "-b", "python"
            )
        )
        == 0
    )
    assert key.is_file()
    assert (
        main(
            encrypt_args(
                tmp_path, image, "-k", str(key), "-o", str(second), "-b", "python"
            )
        )
        == 0
    )
    assert first.read_bytes() == second.read_bytes()


@pytest.mark.parametrize(
    ("args", "message"),
    [
        (["-k", "nope.key"], "Key file not found: nope.key"),
        ([], "decrypt needs the key that was used to encrypt the image"),
    ],
)
def test_decrypt_key_errors_are_explained(
    tmp_path: Path,
    image: np.ndarray,
    capsys: pytest.CaptureFixture,
    args: list[str],
    message: str,
) -> None:
    """Missing keys give a panel with a hint, not a traceback."""
    src = tmp_path / "c.png"
    cv2.imwrite(str(src), image)
    assert main(["decrypt", str(src), *args]) == 1
    text = error_text(capsys)
    assert message in text and "Hint:" in text and "Traceback" not in text


def test_invalid_key_file_is_explained(
    tmp_path: Path, image: np.ndarray, capsys: pytest.CaptureFixture
) -> None:
    """A key file that is not 0s and 1s is rejected with a hint."""
    bad = tmp_path / "bad.key"
    bad.write_text("hello")
    assert main(encrypt_args(tmp_path, image, "-k", str(bad))) == 1
    assert "is not a valid key" in error_text(capsys)


@pytest.mark.parametrize(
    ("output", "message"),
    [
        ("c.jpg", "is a lossy format"),
        ("c.xyz", "Cannot write images with the extension '.xyz'"),
    ],
)
def test_bad_output_formats_are_rejected_before_work(
    tmp_path: Path,
    image: np.ndarray,
    capsys: pytest.CaptureFixture,
    output: str,
    message: str,
) -> None:
    """Lossy or unknown output formats fail up front and leave no key behind."""
    out = tmp_path / output
    assert main(encrypt_args(tmp_path, image, "-o", str(out))) == 1
    assert message in error_text(capsys)
    assert not out.exists() and not out.with_suffix(".key").exists()


def test_missing_rust_backend_is_explained(
    tmp_path: Path,
    image: np.ndarray,
    capsys: pytest.CaptureFixture,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Without the Rust extension, the error says how to build it or what to use."""

    def not_built() -> None:
        raise ImportError("Rust backend not built")

    monkeypatch.setattr("dbcic.stages.load_rust", not_built)
    assert main(encrypt_args(tmp_path, image, "-b", "rust")) == 1
    text = error_text(capsys)
    assert "The Rust backend is not built" in text and "--backend numba" in text


def test_unexpected_errors_hide_the_traceback(
    tmp_path: Path,
    image: np.ndarray,
    capsys: pytest.CaptureFixture,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A bug shows a one-panel summary and a pointer to -v, not a raw traceback."""

    def broken(*_args: object) -> None:
        raise RuntimeError("boom")

    monkeypatch.setattr("dbcic.__main__.run_with_progress", broken)
    assert main(encrypt_args(tmp_path, image)) == 1
    text = error_text(capsys)
    assert "Unexpected error: RuntimeError: boom" in text and "-v" in text
    assert "Traceback" not in text
