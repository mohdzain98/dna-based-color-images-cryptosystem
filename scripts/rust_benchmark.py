"""Time every Rust `dna_core` step against the Python baseline.

Feeds each Rust step the saved Python input from baseline/*.npz, checks the
output matches, and records median times. Writes baseline/rust_timings.json
and the detailed report docs/RUST_BENCHMARKS.md. Run after `make rust-build`.
"""

import argparse
import json
import platform
import statistics
import time
from collections.abc import Callable
from pathlib import Path
from typing import Any

import cv2
import dna_core
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BASES = np.array(list("ACGT"))
BASELINE_KEY = "10" * 128  # fixed key used by capture_baseline.py
PY_STEPS = {  # Rust step -> matching Python baseline key
    "inter_mix": "intermix",
    "mix_rows": "mixrows",
    "apply_acm": "acm",
    "spiral_mixing": "spiral",
    "dna_encode": "encoding",
    "dna_substitute": "substitution",
    "dna_decode": "decoding",
}


def codes(bases: np.ndarray) -> np.ndarray:
    """Base letters to the u8 codes Rust uses (A=0, C=1, G=2, T=3)."""
    return np.searchsorted(BASES, bases).astype(np.uint8)


def planes(stack: np.ndarray) -> list[np.ndarray]:
    """Split a saved (3, ...) array into contiguous uint8 planes."""
    return [np.ascontiguousarray(c, dtype=np.uint8) for c in stack]


def median_time(fn: Callable[[], Any], runs: int) -> tuple[float, Any]:
    """Return the median wall time of `runs` calls and the last result."""
    times, result = [], None
    for _ in range(runs):
        start = time.perf_counter()
        result = fn()
        times.append(time.perf_counter() - start)
    return statistics.median(times), result


def same(got: Any, expected: np.ndarray) -> bool:
    """Compare a Rust result (array or tuple of planes) with a saved array."""
    return bool(
        np.array_equal(
            np.stack(got) if isinstance(got, tuple | list) else got, expected
        )
    )


def bench_image(z: dict, runs: int) -> dict:
    """Time forward, reverse and full-chain Rust calls for one baseline image."""
    h, w = z["image"].shape[:2]
    rm1, rm3, rm4 = (
        np.ascontiguousarray(z[k], dtype=np.uint8) for k in ("rm1", "rm3", "rm4")
    )
    dsm, iv = codes(z["dsm"]), z["iv"].astype(np.uint8)
    b, g, r = (np.ascontiguousarray(c) for c in cv2.split(z["image"]))
    enc, sub = codes(z["5_encoding"]), codes(z["6_substitution"])

    forward = {
        "inter_mix": (lambda: dna_core.inter_mix(r, g, b), z["1_intermix"]),
        "mix_rows": (
            lambda: [dna_core.mix_rows(c, iv) for c in planes(z["1_intermix"])],
            z["2_mixrows"],
        ),
        "apply_acm": (lambda: dna_core.apply_acm(*planes(z["2_mixrows"])), z["3_acm"]),
        "spiral_mixing": (
            lambda: [dna_core.spiral_mixing(c) for c in planes(z["3_acm"])],
            z["4_spiral"],
        ),
        "dna_encode": (
            lambda: [dna_core.dna_encode(c, rm1) for c in planes(z["4_spiral"])],
            enc,
        ),
        "dna_substitute": (
            lambda: [dna_core.dna_substitute(e, dsm, rm3) for e in enc],
            sub,
        ),
        "dna_decode": (
            lambda: [dna_core.dna_decode(s, rm4) for s in sub],
            z["7_decoding"],
        ),
    }
    reverse = {
        "dna_rev_substitute": (
            lambda: [dna_core.dna_rev_substitute(s, dsm, rm3) for s in sub],
            enc,
        ),
        "rev_spiral_mixing": (
            lambda: [dna_core.rev_spiral_mixing(c) for c in planes(z["4_spiral"])],
            z["3_acm"],
        ),
        "rev_apply_acm": (
            lambda: dna_core.rev_apply_acm(*planes(z["3_acm"])),
            z["2_mixrows"],
        ),
        "rev_mix_rows": (
            lambda: [dna_core.rev_mix_rows(c, iv) for c in planes(z["2_mixrows"])],
            z["1_intermix"],
        ),
        "rev_inter_mix": (
            lambda: dna_core.rev_inter_mix(*planes(z["1_intermix"])),
            np.stack([r, g, b]),
        ),
    }

    keys = (iv, rm1, rm3, rm4, dsm)
    chain = {
        "encrypt_1_thread": (
            lambda: dna_core.encrypt(z["image"], *keys, parallel=False),
            z["cipher"],
        ),
        "encrypt_3_threads": (lambda: dna_core.encrypt(z["image"], *keys), z["cipher"]),
        "decrypt_1_thread": (
            lambda: dna_core.decrypt(z["cipher"], *keys, parallel=False),
            z["image"],
        ),
        "decrypt_3_threads": (lambda: dna_core.decrypt(z["cipher"], *keys), z["image"]),
    }

    def end_to_end() -> np.ndarray:
        return dna_core.encrypt(z["image"], *dna_core.derive_keys(BASELINE_KEY, h, w))

    result: dict = {"forward": {}, "reverse": {}, "chain": {}, "keys": {}}
    for group, steps in (("forward", forward), ("reverse", reverse), ("chain", chain)):
        for name, (fn, expected) in steps.items():
            seconds, got = median_time(fn, runs)
            result[group][name] = {"seconds": seconds, "match": same(got, expected)}
    seconds, got = median_time(lambda: dna_core.derive_keys(BASELINE_KEY, h, w), runs)
    match = all(np.array_equal(a, b) for a, b in zip(got, keys, strict=True))
    result["keys"]["derive_keys"] = {"seconds": seconds, "match": match}
    seconds, got = median_time(end_to_end, runs)
    result["keys"]["key_and_encrypt"] = {
        "seconds": seconds,
        "match": same(got, z["cipher"]),
    }
    return result


def fmt_time(seconds: float) -> str:
    """Seconds as ms below one second, else s."""
    return f"{seconds * 1000:.1f} ms" if seconds < 1 else f"{seconds:.2f} s"


def table(header: list[str], rows: list[list[str]], numeric: bool = True) -> str:
    """Markdown table; value columns are right-aligned when `numeric`."""
    align = [":---"] + ["---:" if numeric else ":---"] * (len(header) - 1)
    lines = [header, align, *rows]
    return "\n".join("| " + " | ".join(r) + " |" for r in lines)


def render(report: dict, python: dict) -> str:
    """Build docs/RUST_BENCHMARKS.md from Rust and Python timings."""
    names = list(report["images"])
    env = report["env"]
    forward_tables = []
    for n in names:
        rows = []
        for step, py_key in PY_STEPS.items():
            rust, py = (
                report["images"][n]["forward"][step]["seconds"],
                python[n][py_key],
            )
            rows.append(
                [f"`{step}`", f"{py:.3f} s", fmt_time(rust), f"{py / rust:,.0f}×"]
            )
        forward_tables += [
            f"### {n}",
            table(["Step", "Python", "Rust", "Speedup"], rows),
        ]
    largest = names[-1]
    acm_share = (
        report["images"][largest]["forward"]["apply_acm"]["seconds"]
        / report["images"][largest]["chain"]["encrypt_1_thread"]["seconds"]
    )
    rev_rows = [
        [f"`{step}`"]
        + [fmt_time(report["images"][n]["reverse"][step]["seconds"]) for n in names]
        for step in report["images"][names[0]]["reverse"]
    ]
    chain_tables = []
    for direction in ("encrypt", "decrypt"):
        rows = []
        for n in names:
            py, rust = python[n], report["images"][n]["chain"]
            if direction == "encrypt":
                py_s = sum(py[k] for k in PY_STEPS.values())
            else:
                py_s = py["decrypt_total"] - py["build_params"]
            one, three = (
                rust[f"{direction}_{t}"]["seconds"] for t in ("1_thread", "3_threads")
            )
            rows.append(
                [
                    n,
                    f"{py_s:.2f} s",
                    fmt_time(one),
                    fmt_time(three),
                    f"{py_s / one:,.0f}×",
                    f"{py_s / three:,.0f}×",
                ]
            )
        header = [
            "Image",
            "Python",
            "Rust 1 thread",
            "Rust 3 threads",
            "Speedup 1",
            "Speedup 3",
        ]
        chain_tables += [f"### {direction.capitalize()}", table(header, rows)]
    key_rows, e2e_rows = [], []
    for n in names:
        py, rust = python[n], report["images"][n]["keys"]
        derive, e2e = rust["derive_keys"]["seconds"], rust["key_and_encrypt"]["seconds"]
        key_rows.append(
            [
                n,
                f"{py['build_params']:.2f} s",
                fmt_time(derive),
                f"{py['build_params'] / derive:,.0f}×",
            ]
        )
        e2e_rows.append(
            [
                n,
                f"{py['encrypt_total']:.2f} s",
                fmt_time(e2e),
                f"{py['encrypt_total'] / e2e:,.0f}×",
            ]
        )
    all_match = all(
        v["match"]
        for n in names
        for g in ("forward", "reverse", "chain", "keys")
        for v in report["images"][n][g].values()
    )
    parts = [
        "# Rust port benchmarks",
        "Timings of the Rust `dna_core` extension against the Python baseline in "
        "[`baseline/`](../baseline/README.md). Every Rust step is fed the saved Python "
        "input and its output is checked against the saved Python output.",
        f"All outputs match the Python baseline byte for byte: **{'yes' if all_match else 'no'}**.",
        "## Environment",
        table(
            ["Item", "Value"],
            [
                ["Machine", f"{env['os']}, {env['cpu']}, on AC power"],
                ["Python", env["python"]],
                ["Rust build", "`maturin develop --release`"],
                ["Threads", "steps: 1; full chains: 1, and 3 (one per channel, rayon)"],
                ["Runs", f"median of {report['runs']} per measurement"],
                ["Python timings", "from `baseline/timings.json` (median of 5)"],
            ],
            numeric=False,
        ),
        "Times depend on the machine. Compare only results taken on the same machine.",
        "## Full chains (one `dna_core.encrypt` / `decrypt` call, excluding key setup)",
        *chain_tables,
        "Python encrypt is the sum of its 7 step timings; Python decrypt is the "
        "measured total minus key setup. With 3 threads each colour channel runs on "
        "its own core after inter-channel mixing; the output is identical.",
        "### Key setup (`dna_core.derive_keys` vs `build_params`)",
        "Deriving the IV, rule maps and DSM from the key. Rust reproduces Python's "
        "floating-point and Decimal rounding exactly, so all values are identical.",
        table(["Image", "Python", "Rust", "Speedup"], key_rows),
        "### End to end encryption (key setup + encrypt, 3 threads)",
        "What `encrypt_image(..., backend='rust')` does, against Python's measured total.",
        table(["Image", "Python", "Rust", "Speedup"], e2e_rows),
        "ACM repeats (N-1)² swaps k times per channel (k = largest prime below "
        "half the side, 509 at 1024). Rust turns those swaps into one permutation "
        "(k passes by repeated squaring), computed once per image size and applied "
        "to each channel as a parallel gather, with identical output. ACM is now "
        f"{acm_share:.0%} of the single-thread Rust encryption at {largest}.",
        "## Forward steps (all 3 channels)",
        "Python ACM is the existing Numba version; every other Python step is pure Python.",
        *forward_tables,
        "## Reverse steps, Rust only (all 3 channels)",
        "The baseline timed Python decryption only as a whole, so there is no per-step Python column.",
        table(["Step", *names], rev_rows),
        "## How to read the speedups",
        "- Every step except ACM is compared with pure Python loops, so speedups are "
        "in the hundreds or thousands.\n"
        "- ACM is compared with the existing Numba version, which is already compiled; "
        "its large gain comes from the permutation algorithm, not from Rust itself.\n"
        "- DNA steps in Python also build lists of strings, which Rust does not need.\n"
        "- Rust times include converting arrays between NumPy and Rust.",
        "## Reproduce",
        '```bash\nmake baseline IMAGES="images/fruits.jpg images/fruits512.jpg images/fruits1024.jpg"\n'
        "make rust-build\nmake rust-bench\n```",
    ]
    return "\n\n".join(parts) + "\n"


def main() -> None:
    """Benchmark every baseline image and write the JSON and Markdown reports."""
    parser = argparse.ArgumentParser()
    parser.add_argument("--runs", type=int, default=5)
    args = parser.parse_args()
    python = json.loads((ROOT / "baseline/timings.json").read_text())
    report = {
        "runs": args.runs,
        "env": {
            "os": python.get("os")
            or f"macOS {platform.mac_ver()[0]} ({platform.machine()})",
            "cpu": (ROOT / "baseline/cpu.txt").read_text().strip(),
            "python": platform.python_version(),
        },
        "images": {},
    }
    for path in sorted(ROOT.glob("baseline/*.npz"), key=lambda p: p.stat().st_size):
        with np.load(path) as z:
            report["images"][path.stem] = bench_image(
                {k: z[k] for k in z.files}, args.runs
            )
        print(path.stem, "done")
    (ROOT / "baseline/rust_timings.json").write_text(
        json.dumps(report, indent=2) + "\n"
    )
    (ROOT / "docs/RUST_BENCHMARKS.md").write_text(render(report, python))
    print("Wrote baseline/rust_timings.json and docs/RUST_BENCHMARKS.md")


if __name__ == "__main__":
    main()
