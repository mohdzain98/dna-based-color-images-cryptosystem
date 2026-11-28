#!/usr/bin/env bash
# One-time developer setup: creates .venv, installs the requirements and the
# git pre-commit hook, and builds the Rust extension if Rust is installed.
# Run it with `make setup`. Works on macOS, Linux, and Windows (Git Bash or WSL).
set -euo pipefail

cd "$(dirname "$0")/.."

# The pinned NumPy 1.25 and SciPy 1.10 have wheels for Python 3.10 and 3.11 only.
supported() { "$1" -c 'import sys; sys.exit(0 if (3, 10) <= sys.version_info[:2] <= (3, 11) else 1)' 2>/dev/null; }

PYTHON_BIN=""
for candidate in "${PYTHON:-}" python3.11 python3.10 python3 python; do
  if [ -n "$candidate" ] && command -v "$candidate" >/dev/null 2>&1 && supported "$candidate"; then
    PYTHON_BIN="$candidate"
    break
  fi
done
[ -n "$PYTHON_BIN" ] || { echo "Python 3.10 or 3.11 is required (set PYTHON=/path/to/python)." >&2; exit 1; }

if [ ! -d .venv ]; then
  echo "Creating .venv with $("$PYTHON_BIN" -V) ..."
  "$PYTHON_BIN" -m venv .venv
else
  echo ".venv already exists, keeping it."
fi

if [ -x .venv/bin/python ]; then VENV_PY=.venv/bin/python; ACTIVATE="source .venv/bin/activate"
else VENV_PY=.venv/Scripts/python.exe; ACTIVATE=".venv\\Scripts\\activate"; fi

echo "Installing requirements ..."
"$VENV_PY" -m pip install --quiet --upgrade pip
"$VENV_PY" -m pip install --quiet -r requirements.txt

if git rev-parse --git-dir >/dev/null 2>&1; then
  "$VENV_PY" -m pre_commit install
  echo "Pre-commit hook installed: style checks now run on every commit."
else
  echo "Not inside a git repository, so the pre-commit hook was skipped." >&2
fi

if command -v cargo >/dev/null 2>&1; then
  echo "Building the Rust extension (dna_core) ..."
  (cd rust && VIRTUAL_ENV="$PWD/../.venv" "../$VENV_PY" -m maturin develop --release --quiet)
  RUST_NOTE="Rust extension built: --backend rust is available."
else
  RUST_NOTE="Rust not found: install it from https://rustup.rs, then run 'make rust-build'."
fi

cat <<MSG

Setup done. $RUST_NOTE
Next:
  $ACTIVATE   # optional: use the environment in your shell
  make test    # run the test suite
  make package  # optional: install the dbcic command (then: dbcic encrypt images/fruits.jpg)
Run 'make help' to see every command.
MSG
