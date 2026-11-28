"""Capture per-step outputs and timings of the Python cipher."""

import argparse
import json
import logging
import platform
import statistics
import sys
import time
from pathlib import Path
from typing import Any, Callable

sys.path.insert(0, str(Path.cwd()))

import matplotlib

matplotlib.use("Agg")

import cv2
import numpy as np

from dbcic.cryptosystem import Encryption
from dbcic.pipeline import build_params, decrypt_image, encrypt_image

KEY = "10" * 128  # fixed test key, never use for real data


def timed(times: dict, name: str, fn: Callable[..., Any], *args: Any) -> Any:
    """Run fn and record its duration."""
    start = time.perf_counter()
    result = fn(*args)
    times.setdefault(name, []).append(time.perf_counter() - start)
    return result


def run_once(img: np.ndarray, times: dict) -> dict[str, np.ndarray]:
    """Encrypt and decrypt one image, returning every intermediate output."""
    p = timed(times, "build_params", build_params, img, KEY)
    e = Encryption(img)
    b, g, r = (np.ascontiguousarray(c) for c in cv2.split(img))
    out = {
        "iv": np.array(p.IV),
        "rm1": np.array(p.rm1),
        "rm3": np.array(p.rm3),
        "rm4": np.array(p.rm4),
        "dsm": np.array(p.dsm),
    }

    def keep(step: str, value: Any) -> Any:
        out[step] = np.array(value)
        return value

    x = keep("1_intermix", timed(times, "intermix", e.interMix, r, g, b))
    x = keep("2_mixrows", timed(times, "mixrows", e.mixRows, *x, p.IV))
    x = keep("3_acm", timed(times, "acm", e.applyACM_numba, *x))
    x = keep("4_spiral", timed(times, "spiral", e.spiralMixing, *x))
    x = keep("5_encoding", timed(times, "encoding", e.encoding, *x, p.rm1))
    x = keep(
        "6_substitution",
        timed(times, "substitution", e.substitution, *x, p.dsm, p.rm3),
    )
    x = keep("7_decoding", timed(times, "decoding", e.decoding, *x, p.rm4))
    planes = timed(times, "to_matrix", lambda: [e.toMatrix(c) for c in x])
    cipher = cv2.merge((planes[2], planes[1], planes[0]))
    out["cipher"] = cipher
    out["decrypted"] = timed(times, "decrypt_total", decrypt_image, cipher, KEY)
    timed(times, "encrypt_total", encrypt_image, img, KEY)  # includes build_params
    return out


def os_name() -> str:
    """Return a readable OS name, e.g. 'macOS 15.1 (arm64)'."""
    mac = platform.mac_ver()[0]
    name = f"macOS {mac}" if mac else platform.platform(terse=True)
    return f"{name} ({platform.machine()})"


def load_inputs(
    paths: list[str] | None, rng: np.random.Generator
) -> list[tuple[str, np.ndarray]]:
    """Return (name, image) pairs: the given files, or random images by size."""
    if paths:
        inputs = []
        for path in paths:
            img = cv2.imread(path)
            if img is None:
                raise SystemExit(f"Cannot read image: {path}")
            inputs.append((f"{Path(path).stem}_{img.shape[0]}x{img.shape[1]}", img))
        return inputs
    sizes = [(128, 128), (256, 256), (128, 192), (192, 128)]
    return [
        (f"{h}x{w}", rng.integers(0, 256, (h, w, 3), dtype=np.uint8)) for h, w in sizes
    ]


def main() -> None:
    """Run all test images and save outputs and median timings."""
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default="baseline")
    parser.add_argument("--runs", type=int, default=3)
    parser.add_argument(
        "--images", nargs="+", help="image files to use instead of random ones"
    )
    args = parser.parse_args()
    logging.disable(logging.CRITICAL)
    out_dir = Path(args.out)
    out_dir.mkdir(exist_ok=True)
    rng = np.random.default_rng(0)
    run_once(rng.integers(0, 256, (32, 32, 3), dtype=np.uint8), {})  # JIT warm-up
    report = {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "runs": args.runs,
        "os": os_name(),
    }
    for name, img in load_inputs(args.images, rng):
        times: dict = {}
        try:
            for _ in range(args.runs):
                out = run_once(img, times)
        except IndexError as exc:  # known issue for tall images
            report[name] = {"error": str(exc)}
            print(name, "failed:", exc)
            continue
        ok = bool(np.array_equal(out["decrypted"], img))
        np.savez_compressed(out_dir / f"{name}.npz", image=img, **out)
        report[name] = {k: statistics.median(v) for k, v in times.items()}
        print(name, {k: f"{v:.3f}s" for k, v in report[name].items()})
        report[name]["roundtrip_ok"] = ok
        print(name, "roundtrip_ok:", ok)
        (out_dir / "timings.json").write_text(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
