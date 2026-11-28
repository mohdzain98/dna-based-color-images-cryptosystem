"""Compare Python, NumPy/Numba and Rust on every cipher step.

Feeds each step the saved Python input from baseline/*.npz, checks the output
matches the saved Python output, and records median times for the NumPy/Numba
module (`dbcic/numba_cipher.py`) and the Rust extension (`dna_core`). Python
times come from baseline/timings.json. Writes baseline/rust_timings.json and
docs/RUST_BENCHMARKS.md. Run after `make rust-build`.
"""

import argparse
import json
import platform
import statistics
import sys
import time
from collections.abc import Callable
from pathlib import Path
from typing import Any

import dna_core
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))  # repo root for `dbcic`

import dbcic.numba_cipher as nc  # noqa: E402

BASES = np.array(list("ACGT"))
BASELINE_KEY = "10" * 128  # fixed key used by capture_baseline.py
IMPLS = ("numba", "rust")
FORWARD = {  # step -> Python baseline key
    "inter_mix": "intermix",
    "mix_rows": "mixrows",
    "apply_acm": "acm",
    "spiral_mixing": "spiral",
    "dna_encode": "encoding",
    "dna_substitute": "substitution",
    "dna_decode": "decoding",
}
REVERSE = (
    "rev_substitute",
    "rev_spiral_mixing",
    "rev_apply_acm",
    "rev_mix_rows",
    "rev_inter_mix",
)


def codes(bases: np.ndarray) -> np.ndarray:
    """Base letters to u8 codes (A=0, C=1, G=2, T=3)."""
    return np.searchsorted(BASES, bases).astype(np.uint8)


def planes(stack: np.ndarray) -> list[np.ndarray]:
    """Split a saved (3, ...) array into contiguous uint8 planes."""
    return [np.ascontiguousarray(c, dtype=np.uint8) for c in stack]


def median_time(fn: Callable[[], Any], runs: int) -> tuple[float, Any]:
    """Median wall time of `runs` calls, after one untimed warm-up call."""
    result = fn()
    times = []
    for _ in range(runs):
        start = time.perf_counter()
        result = fn()
        times.append(time.perf_counter() - start)
    return statistics.median(times), result


def same(got: Any, expected: np.ndarray) -> bool:
    """Compare a result (array or tuple of planes) with a saved array."""
    return bool(
        np.array_equal(
            np.stack(got) if isinstance(got, tuple | list) else got, expected
        )
    )


def step_calls(z: dict) -> dict[str, dict[str, tuple[Callable[[], Any], np.ndarray]]]:
    """Per implementation: step name -> (call on saved input, expected output)."""
    iv, dsm = z["iv"].astype(np.uint8), codes(z["dsm"])
    rm1, rm3, rm4 = (
        np.ascontiguousarray(z[k], dtype=np.uint8) for k in ("rm1", "rm3", "rm4")
    )
    b, g, r = (np.ascontiguousarray(z["image"][:, :, c]) for c in range(3))
    enc, sub = codes(z["5_encoding"]), codes(z["6_substitution"])
    keys = (iv, rm1, rm3, rm4, dsm)
    h, w = z["image"].shape[:2]
    rgb = np.stack([r, g, b])

    calls: dict = {impl: {} for impl in IMPLS}
    for impl, m in (("numba", nc), ("rust", dna_core)):
        rev_sub = (
            (lambda s, m=m: m.dna_substitute(s, dsm, rm3, reverse=True))
            if impl == "numba"
            else (lambda s, m=m: m.dna_rev_substitute(s, dsm, rm3))
        )
        rev_acm = (
            (lambda p, m=m: m.apply_acm(*p, reverse=True))
            if impl == "numba"
            else (lambda p, m=m: m.rev_apply_acm(*p))
        )
        calls[impl] = {
            "inter_mix": (lambda m=m: m.inter_mix(r, g, b), z["1_intermix"]),
            "mix_rows": (
                lambda m=m: [m.mix_rows(c, iv) for c in planes(z["1_intermix"])],
                z["2_mixrows"],
            ),
            "apply_acm": (lambda m=m: m.apply_acm(*planes(z["2_mixrows"])), z["3_acm"]),
            "spiral_mixing": (
                lambda m=m: [m.spiral_mixing(c) for c in planes(z["3_acm"])],
                z["4_spiral"],
            ),
            "dna_encode": (
                lambda m=m: [m.dna_encode(c, rm1) for c in planes(z["4_spiral"])],
                enc,
            ),
            "dna_substitute": (
                lambda m=m: [m.dna_substitute(e, dsm, rm3) for e in enc],
                sub,
            ),
            "dna_decode": (
                lambda m=m: [m.dna_decode(s, rm4) for s in sub],
                z["7_decoding"],
            ),
            "rev_substitute": (lambda f=rev_sub: [f(s) for s in sub], enc),
            "rev_spiral_mixing": (
                lambda m=m: [m.rev_spiral_mixing(c) for c in planes(z["4_spiral"])],
                z["3_acm"],
            ),
            "rev_apply_acm": (lambda f=rev_acm: f(planes(z["3_acm"])), z["2_mixrows"]),
            "rev_mix_rows": (
                lambda m=m: [m.rev_mix_rows(c, iv) for c in planes(z["2_mixrows"])],
                z["1_intermix"],
            ),
            "rev_inter_mix": (
                lambda m=m: m.rev_inter_mix(*planes(z["1_intermix"])),
                rgb,
            ),
            "encrypt": (lambda m=m: m.encrypt(z["image"], *keys), z["cipher"]),
            "decrypt": (lambda m=m: m.decrypt(z["cipher"], *keys), z["image"]),
            "derive_keys": (lambda m=m: m.derive_keys(BASELINE_KEY, h, w), keys),
            "key_and_encrypt": (
                lambda m=m: m.encrypt(z["image"], *m.derive_keys(BASELINE_KEY, h, w)),
                z["cipher"],
            ),
        }
    calls["rust"]["encrypt_1_thread"] = (
        lambda: dna_core.encrypt(z["image"], *keys, parallel=False),
        z["cipher"],
    )
    calls["rust"]["decrypt_1_thread"] = (
        lambda: dna_core.decrypt(z["cipher"], *keys, parallel=False),
        z["image"],
    )
    return calls


def bench_image(z: dict, runs: int) -> dict:
    """Time every call of both implementations and check each output."""
    result: dict = {impl: {} for impl in IMPLS}
    for impl, calls in step_calls(z).items():
        for name, (fn, expected) in calls.items():
            seconds, got = median_time(fn, runs)
            if name == "derive_keys":
                match = all(
                    np.array_equal(a, b) for a, b in zip(got, expected, strict=True)
                )
            else:
                match = same(got, expected)
            result[impl][name] = {"seconds": seconds, "match": match}
    return result


def fmt_time(seconds: float) -> str:
    """Seconds as ms below one second, else s."""
    return f"{seconds * 1000:.1f} ms" if seconds < 1 else f"{seconds:.2f} s"


def ratio(slow: float, fast: float) -> str:
    """Speedup of `fast` over `slow`, e.g. '12×'."""
    return f"{slow / fast:,.0f}×" if slow / fast >= 10 else f"{slow / fast:.1f}×"


def table(header: list[str], rows: list[list[str]], numeric: bool = True) -> str:
    """Markdown table; value columns are right-aligned when `numeric`."""
    align = [":---"] + ["---:" if numeric else ":---"] * (len(header) - 1)
    return "\n".join("| " + " | ".join(r) + " |" for r in [header, align, *rows])


def python_time(py: dict, what: str) -> float:
    """Python baseline seconds for a full-chain measurement."""
    steps = sum(py[k] for k in FORWARD.values())
    return {
        "encrypt": steps,
        "decrypt": py["decrypt_total"] - py["build_params"],
        "derive_keys": py["build_params"],
        "key_and_encrypt": py["encrypt_total"],
    }[what]


def render(report: dict, python: dict) -> str:
    """Build docs/RUST_BENCHMARKS.md from the three implementations' timings."""
    names, env = list(report["images"]), report["env"]
    res = report["images"]
    t = lambda n, impl, step: res[n][impl][step]["seconds"]  # noqa: E731

    chain_tables = []
    for what, title in (
        ("encrypt", "Encrypt (excluding key setup)"),
        ("decrypt", "Decrypt (excluding key setup)"),
        ("derive_keys", "Key setup"),
        ("key_and_encrypt", "Key setup + encrypt (end to end)"),
    ):
        rows = []
        for n in names:
            py, nb, rs = (
                python_time(python[n], what),
                t(n, "numba", what),
                t(n, "rust", what),
            )
            rust_cols = [fmt_time(rs)]
            if what in ("encrypt", "decrypt"):
                rust_cols = [fmt_time(t(n, "rust", f"{what}_1_thread")), fmt_time(rs)]
            rows.append(
                [
                    n,
                    f"{py:.2f} s",
                    fmt_time(nb),
                    *rust_cols,
                    ratio(py, nb),
                    ratio(nb, rs),
                ]
            )
        rust_head = (
            ["Rust 1 thread", "Rust 3 threads"]
            if what in ("encrypt", "decrypt")
            else ["Rust"]
        )
        header = [
            "Image",
            "Python",
            "NumPy/Numba",
            *rust_head,
            "Numba vs Python",
            "Rust vs Numba",
        ]
        chain_tables += [f"### {title}", table(header, rows)]

    step_tables = []
    for n in names:
        rows = [
            [
                f"`{step}`",
                f"{python[n][key]:.3f} s",
                fmt_time(t(n, "numba", step)),
                fmt_time(t(n, "rust", step)),
                ratio(python[n][key], t(n, "numba", step)),
                ratio(t(n, "numba", step), t(n, "rust", step)),
            ]
            for step, key in FORWARD.items()
        ]
        rows += [
            [
                f"`{step}`",
                "—",
                fmt_time(t(n, "numba", step)),
                fmt_time(t(n, "rust", step)),
                "—",
                ratio(t(n, "numba", step), t(n, "rust", step)),
            ]
            for step in REVERSE
        ]
        header = [
            "Step",
            "Python",
            "NumPy/Numba",
            "Rust",
            "Numba vs Python",
            "Rust vs Numba",
        ]
        step_tables += [f"### {n}", table(header, rows)]

    all_match = all(
        v["match"] for n in names for impl in IMPLS for v in res[n][impl].values()
    )
    first = report["numba_first_call"]
    largest = names[-1]
    numba_wins = [
        f"`{step}` ({fmt_time(t(largest, 'numba', step))} vs {fmt_time(t(largest, 'rust', step))})"
        for step in [*FORWARD, *REVERSE]
        if t(largest, "rust", step) > t(largest, "numba", step)
    ]
    wins_note = (
        f"- Numba is faster than single-thread Rust on {', '.join(numba_wins)} at "
        f"{largest}. The Rust spiral port checks every index Python-style through a "
        "function pointer; that is the next thing to optimise in Rust."
        if numba_wins
        else "- Rust is at least as fast as NumPy/Numba on every step."
    )
    parts = [
        "# Benchmarks: Python, NumPy/Numba and Rust",
        "Three implementations of the same cipher, timed on the same inputs: the "
        "original Python code (the [baseline](../baseline/README.md)), a NumPy/Numba "
        "rewrite (`dbcic/numba_cipher.py`) and the Rust extension (`rust/`, `dna_core`). "
        "Every NumPy/Numba and Rust result is checked against the saved Python output.",
        f"All outputs match the Python baseline byte for byte: **{'yes' if all_match else 'no'}**.",
        "## Environment",
        table(
            ["Item", "Value"],
            [
                ["Machine", f"{env['os']}, {env['cpu']}, on AC power"],
                [
                    "Python",
                    f"{env['python']}, NumPy {env['numpy']}, Numba {env['numba']}",
                ],
                ["Rust build", "`maturin develop --release`"],
                [
                    "Threads",
                    "Python and NumPy/Numba: 1. Rust: 1, and 3 for full chains (one per channel)",
                ],
                ["Runs", f"median of {report['runs']} after one warm-up call"],
                ["Python timings", "from `baseline/timings.json` (median of 5)"],
            ],
            numeric=False,
        ),
        "Times depend on the machine. Compare only results taken on the same machine.",
        "## Full chains",
        "Python encrypt is the sum of its 7 step timings; Python decrypt is the "
        "measured total minus key setup. *Numba vs Python* is the gain from NumPy and "
        "Numba alone; *Rust vs Numba* is the gain Rust adds over that (3 threads "
        "where shown).",
        *chain_tables,
        "## Steps (all 3 channels, single thread)",
        "Python ACM is the original Numba swap loop; every other Python step is pure "
        "Python. The baseline timed Python decryption only as a whole, so reverse "
        "steps have no Python column.",
        *step_tables,
        "## Numba first call",
        f"The first NumPy/Numba encryption in a fresh process took {fmt_time(first)} "
        f"({names[0]}), which includes loading Numba's cached compiled code (or "
        "compiling it on the very first run). The tables above exclude it.",
        "## How to read the results",
        "- Most of the gain over the original code comes from leaving pure Python "
        "loops: NumPy/Numba alone is hundreds of times faster.\n"
        "- ACM uses the same idea in both rewrites: its k passes of swaps become one "
        "permutation computed once per image size. That algorithm, not the language, "
        "is why ACM is fast in both.\n"
        "- Rust vs Numba is mostly the language gain: tighter loops, no NumPy "
        "temporaries, and 3 threads for the full chain. One algorithmic difference: "
        "Rust spiral mixing runs in the log domain (3 generates the group mod 257, so "
        "⊗ becomes a wrapping u8 add), which shortens its serial dependency chain.\n"
        "- Python DNA steps also build lists of strings, which neither rewrite needs.\n"
        "- All times include converting arrays between NumPy and Rust.\n" + wins_note,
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
    import numba

    python = json.loads((ROOT / "baseline/timings.json").read_text())
    paths = sorted(ROOT.glob("baseline/*.npz"), key=lambda p: p.stat().st_size)
    with np.load(paths[0]) as z:  # first call in this process, before any warm-up
        image, h, w = z["image"], *z["image"].shape[:2]
        start = time.perf_counter()
        nc.encrypt(image, *nc.derive_keys(BASELINE_KEY, h, w))
        first_call = time.perf_counter() - start
    report = {
        "runs": args.runs,
        "numba_first_call": first_call,
        "env": {
            "os": python.get("os")
            or f"macOS {platform.mac_ver()[0]} ({platform.machine()})",
            "cpu": (ROOT / "baseline/cpu.txt").read_text().strip(),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "numba": numba.__version__,
        },
        "images": {},
    }
    for path in paths:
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
