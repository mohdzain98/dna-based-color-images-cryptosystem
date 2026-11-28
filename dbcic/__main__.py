"""Command line interface: dbcic encrypt|decrypt IMAGE.

Runs the cipher step by step with a progress bar. Encrypt reuses the key in
--key-file or generates one; decrypt needs that key file. User errors are
shown as rich panels with a hint instead of tracebacks.
"""

import argparse
import logging
import os
from collections.abc import Callable
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")  # cipher classes call plt.show()

import cv2  # noqa: E402
import numpy as np  # noqa: E402
from numpy.typing import NDArray  # noqa: E402
from rich.console import Console  # noqa: E402
from rich.panel import Panel  # noqa: E402
from rich.text import Text  # noqa: E402
from tqdm import tqdm  # noqa: E402
from tqdm.contrib.logging import logging_redirect_tqdm  # noqa: E402

from dbcic.pipeline import MIN_KEY_BITS, check_image, generate_key  # noqa: E402
from dbcic.stages import stages  # noqa: E402

BACKENDS = ("python", "numba", "rust")
LOSSLESS = {".png", ".bmp", ".tif", ".tiff", ".ppm", ".pgm", ".pnm"}
console = Console(stderr=True, highlight=False)

DESCRIPTION = """\
dbcic: DNA based color image cryptosystem.

Encrypts and decrypts colour images with chaotic maps, spiral mixing and
DNA coding. Images must be square with an even side (e.g. 256x256).
"""

EXAMPLES = """\
options for encrypt and decrypt:
  -o PATH, --output PATH
                        output image path
                        (default: <image>_cipher.png or <image>_decrypted.png)
  -k PATH, --key-file PATH
                        encrypt: key file to use; if it does not exist, a new key
                        is generated and saved there (default: the output path
                        with .key). decrypt: the .key file written when the image
                        was encrypted (required)
  -b {python,numba,rust}, --backend {python,numba,rust}
                        implementation: python (default), numba or rust;
                        all give identical results
  --no-progress         hide the progress bar
  -v, --verbose         show the cipher's internal log messages

examples:
  dbcic encrypt images/fruits.jpg
      encrypt with a new random key; writes images/fruits_cipher.png
      and its key images/fruits_cipher.key

  dbcic encrypt images/fruits.jpg  -o cipher.png  -k my.key  --backend rust
      encrypt with the key in my.key, using the Rust core; if my.key does
      not exist yet, a new key is generated and saved there

  dbcic decrypt cipher.png  -k my.key  -o plain.png  --backend numba
      decrypt with the same key file, using the NumPy/Numba implementation

backends (all give byte-identical results):
  python   original Python code (default, slowest)
  numba    NumPy/Numba, no Rust needed
  rust     Rust core, fastest (needs `make package` or `make rust-build`)

run `dbcic encrypt --help` or `dbcic decrypt --help` for each command's options.
"""

COMMAND_EXAMPLES = {
    "encrypt": """\
examples:
  dbcic encrypt images/fruits.jpg
  dbcic encrypt images/fruits.jpg  -o cipher.png
  dbcic encrypt images/fruits.jpg  -o cipher.png  -k my.key  --backend numba
""",
    "decrypt": """\
examples:
  dbcic decrypt images/fruits_cipher.png  -k images/fruits_cipher.key
  dbcic decrypt cipher.png  -k my.key  -o plain.png  --backend rust
""",
}


def build_parser() -> argparse.ArgumentParser:
    """Create the argument parser with encrypt and decrypt subcommands."""
    parser = argparse.ArgumentParser(
        prog="dbcic",
        description=DESCRIPTION,
        epilog=EXAMPLES,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    sub = parser.add_subparsers(
        dest="command", required=True, metavar="{encrypt,decrypt}"
    )
    helps = {"encrypt": "encrypt an image", "decrypt": "decrypt a cipher image"}
    for name, text in helps.items():
        cmd = sub.add_parser(
            name,
            help=text,
            description=f"dbcic {name}: {text}.",
            epilog=COMMAND_EXAMPLES[name],
            formatter_class=argparse.RawDescriptionHelpFormatter,
        )
        cmd.add_argument("image", type=Path, help="input image path")
        default_out = (
            "<image>_cipher.png" if name == "encrypt" else "<image>_decrypted.png"
        )
        cmd.add_argument(
            "-o", "--output", type=Path, metavar="PATH",
            help=f"output image path (default: {default_out})",
        )  # fmt: skip
        key_help = (
            "key file to use; if it does not exist, a new key is generated and "
            "saved there (default: the output path with .key)"
            if name == "encrypt"
            else "the .key file written when the image was encrypted (required)"
        )
        cmd.add_argument("-k", "--key-file", type=Path, metavar="PATH", help=key_help)
        cmd.add_argument(
            "-b", "--backend", choices=BACKENDS, default="python",
            help="implementation: python (default), numba or rust; all give identical results",
        )  # fmt: skip
        cmd.add_argument(
            "--no-progress", action="store_true", help="hide the progress bar"
        )
        cmd.add_argument(
            "-v", "--verbose", action="store_true",
            help="show the cipher's internal log messages",
        )  # fmt: skip
    return parser


class CliError(Exception):
    """A problem the user can fix: shown as a short panel, never a traceback."""

    def __init__(self, message: str, hint: str | None = None) -> None:
        super().__init__(message)
        self.message, self.hint = message, hint


def show_error(err: CliError) -> None:
    """Print a CliError as a red rich panel on stderr."""
    body = Text(err.message)
    if err.hint:
        body.append("\n\nHint: ", style="bold yellow").append(err.hint)
    console.print(
        Panel(
            body,
            title="dbcic error",
            title_align="left",
            border_style="red",
            expand=False,
        )
    )


def load_image(path: Path) -> NDArray[np.uint8]:
    """Read and validate the input image; raises CliError if unusable."""
    if not path.exists():
        raise CliError(f"Image not found: {path}", "Check the path and file name.")
    if path.is_dir():
        raise CliError(
            f"{path} is a folder, not an image.",
            "Pass an image file, e.g. images/fruits.jpg.",
        )
    image = cv2.imread(str(path))
    if image is None:
        raise CliError(
            f"Cannot read {path} as an image.",
            "Use a common image format such as .png, .jpg or .bmp.",
        )
    try:
        check_image(image)
    except ValueError as err:
        raise CliError(
            str(err), "Resize or crop the image to a square with an even side first."
        ) from err
    return image


def read_key(path: Path) -> str:
    """Read and check a key file; raises CliError if unusable."""
    try:
        key = path.read_text().strip()
    except (OSError, UnicodeDecodeError) as err:
        raise CliError(
            f"Cannot read key file {path}.",
            "Pass the .key text file written by `dbcic encrypt`.",
        ) from err
    if len(key) < MIN_KEY_BITS or set(key) - {"0", "1"}:
        raise CliError(
            f"{path} is not a valid key.",
            f"A key is one line of 0s and 1s with at least {MIN_KEY_BITS} digits, as written by `dbcic encrypt`.",
        )
    return key


def resolve_key(args: argparse.Namespace, output: Path) -> tuple[str, Path | None]:
    """Return (key, path to save a new key to, or None if the key already exists).

    Encrypt reuses an existing key file or generates a new key for a path
    that does not exist yet. Decrypt needs an existing key file.
    """
    hint = "Pass the .key file written when the image was encrypted, e.g. -k images/fruits_cipher.key."
    if args.command == "decrypt":
        if args.key_file is None:
            raise CliError(
                "decrypt needs the key that was used to encrypt the image.", hint
            )
        if not args.key_file.is_file():
            raise CliError(f"Key file not found: {args.key_file}", hint)
        return read_key(args.key_file), None
    path = args.key_file or output.with_suffix(".key")
    if args.key_file and path.is_file():
        return read_key(path), None
    if path.is_dir():
        raise CliError(
            f"Key path {path} is a folder.", "Pass a file name such as my.key."
        )
    return generate_key(), path


def check_output(args: argparse.Namespace, output: Path) -> None:
    """Fail early for output formats OpenCV cannot write or that would lose data."""
    if not cv2.haveImageWriter(str(output)):
        raise CliError(
            f"Cannot write images with the extension '{output.suffix}'.", "Use .png."
        )
    if args.command == "encrypt" and output.suffix.lower() not in LOSSLESS:
        raise CliError(
            f"'{output.suffix}' is a lossy format: the cipher image could never be decrypted.",
            "Save the cipher as .png (or .bmp / .tif).",
        )


def save(path: Path, write: Callable[[Path], bool], what: str) -> None:
    """Create the parent folder and write the file; raises CliError on failure."""
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        ok = write(path)
    except (OSError, cv2.error) as err:
        raise CliError(
            f"Cannot write the {what} to {path}.", "Check that the folder is writable."
        ) from err
    if not ok:
        raise CliError(
            f"Cannot write the {what} to {path}.",
            "Check the folder and the file extension (.png).",
        )


def run_with_progress(
    args: argparse.Namespace, image: NDArray[np.uint8], key: str
) -> NDArray[np.uint8]:
    """Run the cipher stage by stage, showing each step in a progress bar.

    The bar is hidden with --no-progress or when stderr is not a terminal.
    """
    state, steps = stages(args.command, image, key, args.backend)
    label = f"{args.command} [{args.backend}]"
    width = max(len(name) for name, _ in steps)
    bar = tqdm(
        total=len(steps),
        disable=True if args.no_progress else None,
        bar_format="{desc} {percentage:3.0f}%|{bar:20}| {n_fmt}/{total_fmt} [{elapsed}]",
    )
    with bar, logging_redirect_tqdm():  # keep log lines from breaking the bar
        for name, step in steps:
            bar.set_description_str(f"{label} {name:<{width}}")
            step(state)
            bar.update()
        bar.set_description_str(f"{label} {'done':<{width}}")
    return state["out"]


def run(args: argparse.Namespace) -> None:
    """Load, check, run and save; raises CliError for anything the user can fix."""
    image = load_image(args.image)
    suffix = "cipher" if args.command == "encrypt" else "decrypted"
    output = args.output or args.image.with_name(f"{args.image.stem}_{suffix}.png")
    check_output(args, output)
    key, new_key_path = resolve_key(args, output)
    try:
        result = run_with_progress(args, image, key)
    except ImportError as err:
        raise CliError(
            "The Rust backend is not built.",
            "Run `make package` (or `make rust-build`), or use --backend numba.",
        ) from err
    save(output, lambda p: cv2.imwrite(str(p), result), "image")
    console.print(f"[green]✓[/green] Saved {output}")
    if new_key_path:  # only after success, so a failed run leaves no key behind
        save(new_key_path, lambda p: p.write_text(key + "\n") > 0, "key")
        console.print(
            f"[yellow]![/yellow] New key saved to {new_key_path} — keep it, you need it to decrypt."
        )


def main(argv: list[str] | None = None) -> int:
    """Run the CLI and return a process exit code (0 ok, 1 error)."""
    args = build_parser().parse_args(argv)
    if not args.verbose:  # internal step logs would break up the progress bar
        logging.getLogger("cryptosystem").setLevel(logging.WARNING)
    try:
        run(args)
    except CliError as err:
        show_error(err)
        return 1
    except Exception as err:  # noqa: BLE001 - last resort: no raw traceback for users
        if args.verbose:
            console.print_exception()
        show_error(
            CliError(
                f"Unexpected error: {type(err).__name__}: {err}",
                "Run again with -v for the full traceback.",
            )
        )
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
