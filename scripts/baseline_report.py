"""Render baseline/README.md from timings.json as readable KPI tables.

Reads the median timings written by capture_baseline.py plus the commit,
CPU and package files that `make baseline` saves next to them. Re-run after
every capture so the README always matches timings.json.
"""

import argparse
import json
import platform
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # repo root for `dbcic`

from dbcic.analysis.performance import calculate_et_and_cpb  # noqa: E402

STEPS = [
    ("intermix", "1. Inter-channel mixing"),
    ("mixrows", "2. Mix rows"),
    ("acm", "3. Arnold cat map"),
    ("spiral", "4. Spiral mixing"),
    ("encoding", "5. DNA encoding"),
    ("substitution", "6. DNA substitution"),
    ("decoding", "7. DNA decoding"),
    ("to_matrix", "Back to matrix"),
]
CPU_GHZ = 3.2  # Apple M1 performance cores


def read_text(path: Path) -> str:
    """Return a file's stripped text, or 'not recorded' if it is missing."""
    return path.read_text().strip() if path.exists() else "not recorded"


def size_of(name: str) -> tuple[int, int]:
    """Parse (height, width) from a result name such as 'fruits_256x256'."""
    h, w = name.rsplit("_", 1)[-1].split("x")
    return int(h), int(w)


def table(header: list[str], rows: list[list[str]], numeric: bool = True) -> str:
    """Return a Markdown table; value columns are right-aligned when `numeric`."""
    align = [":---"] + ["---:" if numeric else ":---"] * (len(header) - 1)
    lines = [header, align, *rows]
    return "\n".join("| " + " | ".join(r) + " |" for r in lines)


def current_os() -> str:
    """Return this machine's OS, used when timings.json has no 'os' entry."""
    mac = platform.mac_ver()[0]
    name = f"macOS {mac}" if mac else platform.platform(terse=True)
    return f"{name} ({platform.machine()})"


def render(out_dir: Path) -> str:
    """Build the README text for one baseline directory."""
    report = json.loads((out_dir / "timings.json").read_text())
    images = {k: v for k, v in report.items() if isinstance(v, dict)}
    done = {k: v for k, v in images.items() if "error" not in v}
    names = list(done)

    kpi_rows = []
    for name, t in done.items():
        speed = calculate_et_and_cpb([size_of(name)], [t["encrypt_total"]], CPU_GHZ)[0]
        kpi_rows.append(
            [
                name,
                f"{t['encrypt_total']:.2f}",
                f"{t['decrypt_total']:.2f}",
                f"{t['build_params']:.2f}",
                f"{speed['ET (bytes/sec)'] / 1024:.1f}",
                f"{speed['CPB (cycles/byte)']:,.0f}",
                "yes" if t.get("roundtrip_ok") else "**no**",
            ]
        )

    step_rows = [
        [label, *(f"{done[n][key]:.3f}" for n in names)]
        for key, label in STEPS
        if all(key in done[n] for n in names)
    ]
    step_rows.append(
        ["**Sum of steps**"]
        + [
            f"**{sum(done[n][k] for k, _ in STEPS if k in done[n]):.3f}**"
            for n in names
        ]
    )

    share_rows = []
    for key, label in STEPS[:-1]:
        share_rows.append(
            [label]
            + [
                f"{done[n][key] / sum(done[n][k] for k, _ in STEPS) * 100:.1f}%"
                for n in names
            ]
        )

    os_label = report.get("os") or current_os()
    failed = {k: v["error"] for k, v in images.items() if "error" in v}
    parts = [
        "# Python baseline",
        "Reference timings and outputs of the Python cipher, captured with "
        "`make baseline` for the Rust port. Times are medians in seconds. "
        "Regenerate this file with `python scripts/baseline_report.py`.",
        "## Environment",
        table(
            ["Item", "Value"],
            [
                ["Commit", f"`{read_text(out_dir / 'commit.txt')}`"],
                ["OS", os_label],
                ["CPU", read_text(out_dir / "cpu.txt")],
                ["Python", report.get("python", "not recorded")],
                ["NumPy", report.get("numpy", "not recorded")],
                ["Runs per image", str(report.get("runs", "not recorded"))],
                ["Packages", "`requirements.lock`"],
            ],
            numeric=False,
        ),
        f"All runs were made on one machine: {os_label} on an "
        f"{read_text(out_dir / 'cpu.txt')}, on AC power. "
        "Timings depend on the CPU, OS, power state and background load, so "
        "compare Rust and Python only on this same machine.",
        "## KPIs",
        table(
            [
                "Image",
                "Encrypt (s)",
                "Decrypt (s)",
                "Key setup (s)",
                "Throughput (KB/s)",
                "Cycles/byte",
                "Round trip",
            ],
            kpi_rows,
        ),
        "Encrypt and decrypt include key setup (`build_params`). Throughput and "
        f"cycles/byte use encrypt time, 3 bytes per pixel and a {CPU_GHZ} GHz clock.",
        "## Encryption steps (s)",
        table(["Step", *names], step_rows),
        "Steps exclude key setup. Steps 5 to 7 include building Python lists of "
        "DNA strings, which a Rust port will not need.",
        "## Share of step time",
        table(["Step", *names], share_rows),
        "## Files",
        table(
            ["File", "In git", "Contents"],
            [
                ["`timings.json`", "yes", "raw median timings"],
                ["`commit.txt`, `cpu.txt`, `requirements.lock`", "yes", "environment"],
                [
                    "`<image>_<h>x<w>.npz`",
                    "no (local)",
                    "input, maps, every step output, cipher, decrypted",
                ],
            ],
            numeric=False,
        ),
    ]
    if failed:
        parts += [
            "## Failed",
            table(
                ["Image", "Error"], [[k, v] for k, v in failed.items()], numeric=False
            ),
        ]
    return "\n\n".join(parts) + "\n"


def main() -> None:
    """Write README.md into the baseline directory."""
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default="baseline")
    out_dir = Path(parser.parse_args().out)
    (out_dir / "README.md").write_text(render(out_dir))
    print(f"Wrote {out_dir / 'README.md'}")


if __name__ == "__main__":
    main()
