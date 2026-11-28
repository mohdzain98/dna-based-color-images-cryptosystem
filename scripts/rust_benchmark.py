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

    def encrypt() -> np.ndarray:
        x = dna_core.inter_mix(r, g, b)
        x = [dna_core.mix_rows(c, iv) for c in x]
        x = dna_core.apply_acm(*x)
        out = []
        for c in x:
            bases = dna_core.dna_encode(dna_core.spiral_mixing(c), rm1)
            bases = dna_core.dna_substitute(bases, dsm, rm3)
            out.append(dna_core.dna_decode(bases, rm4).reshape(h, w))
        return cv2.merge((out[2], out[1], out[0]))

    def decrypt() -> np.ndarray:
        cb, cg, cr = (np.ascontiguousarray(c) for c in cv2.split(z["cipher"]))
        x = []
        for c in (cr, cg, cb):
            bases = dna_core.dna_rev_substitute(dna_core.dna_encode(c, rm4), dsm, rm3)
            x.append(
                dna_core.rev_spiral_mixing(
                    dna_core.dna_decode(bases, rm1).reshape(h, w)
                )
            )
        x = dna_core.rev_apply_acm(*x)
        x = [dna_core.rev_mix_rows(c, iv) for c in x]
        rr, gg, bb = dna_core.rev_inter_mix(*x)
        return cv2.merge((bb, gg, rr))

    result: dict = {"forward": {}, "reverse": {}, "chain": {}}
    for group, steps in (("forward", forward), ("reverse", reverse)):
        for name, (fn, expected) in steps.items():
            seconds, got = median_time(fn, runs)
            result[group][name] = {"seconds": seconds, "match": same(got, expected)}
    for name, fn, expected in (
        ("encrypt", encrypt, z["cipher"]),
        ("decrypt", decrypt, z["image"]),
    ):
        seconds, got = median_time(fn, runs)
        result["chain"][name] = {"seconds": seconds, "match": same(got, expected)}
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
        / report["images"][largest]["chain"]["encrypt"]["seconds"]
    )
    rev_rows = [
        [f"`{step}`"]
        + [fmt_time(report["images"][n]["reverse"][step]["seconds"]) for n in names]
        for step in report["images"][names[0]]["reverse"]
    ]
    chain_rows = []
    for n in names:
        py, rust = python[n], report["images"][n]["chain"]
        steps_py = sum(py[k] for k in PY_STEPS.values())
        chain_rows.append(
            [
                n,
                f"{steps_py:.2f} s",
                fmt_time(rust["encrypt"]["seconds"]),
                f"{steps_py / rust['encrypt']['seconds']:,.0f}×",
                f"{py['decrypt_total'] - py['build_params']:.2f} s",
                fmt_time(rust["decrypt"]["seconds"]),
                f"{(py['decrypt_total'] - py['build_params']) / rust['decrypt']['seconds']:,.0f}×",
                f"{py['build_params']:.2f} s",
            ]
        )
    all_match = all(
        v["match"]
        for n in names
        for g in ("forward", "reverse", "chain")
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
                ["Rust build", "`maturin develop --release`, single thread"],
                ["Runs", f"median of {report['runs']} per measurement"],
                ["Python timings", "from `baseline/timings.json` (median of 5)"],
            ],
            numeric=False,
        ),
        "Times depend on the machine. Compare only results taken on the same machine.",
        "## Full chains (all 3 channels, excluding key setup)",
        table(
            [
                "Image",
                "Python encrypt",
                "Rust encrypt",
                "Speedup",
                "Python decrypt",
                "Rust decrypt",
                "Speedup",
                "Key setup (Python)",
            ],
            chain_rows,
        ),
        "Python encrypt is the sum of its 7 step timings. Python decrypt is the "
        "measured total minus key setup. Key setup (`build_params`) is not ported "
        "yet and runs in Python for both.",
        f"ACM is {acm_share:.0%} of the Rust encryption time at {largest}: it repeats "
        "its swaps k times (k = largest prime below half the side, 509 at 1024), so "
        "it is the step to optimise next.",
        "## Forward steps (all 3 channels)",
        "Python ACM is the existing Numba version; every other Python step is pure Python.",
        *forward_tables,
        "## Reverse steps, Rust only (all 3 channels)",
        "The baseline timed Python decryption only as a whole, so there is no per-step Python column.",
        table(["Step", *names], rev_rows),
        "## How to read the speedups",
        "- Every step except ACM is compared with pure Python loops, so speedups are "
        "in the hundreds or thousands.\n"
        "- ACM is compared with the existing Numba version, which is already compiled, "
        "so the gain there is a few times, not hundreds.\n"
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
