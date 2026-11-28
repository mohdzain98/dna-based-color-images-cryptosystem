# Python baseline

Reference timings and outputs of the Python cipher, captured with `make baseline` for the Rust port. Times are medians in seconds. Regenerate this file with `python scripts/baseline_report.py`.

## Environment

| Item | Value |
| :--- | :--- |
| Commit | `890df1837311e3667e5c2c010b76e13e720b413b` |
| OS | macOS 26.5.2 (arm64) |
| CPU | Apple M1 |
| Python | 3.11.5 |
| NumPy | 1.25.2 |
| Runs per image | 5 |
| Packages | `requirements.lock` |

All runs were made on one machine: macOS 26.5.2 (arm64) on an Apple M1, on AC power. Timings depend on the CPU, OS, power state and background load, so compare Rust and Python only on this same machine.

## KPIs

| Image | Encrypt (s) | Decrypt (s) | Key setup (s) | Throughput (KB/s) | Cycles/byte | Round trip |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| fruits_256x256 | 6.84 | 5.37 | 0.57 | 28.1 | 111,262 | yes |
| fruits512_512x512 | 27.22 | 21.80 | 2.10 | 28.2 | 110,759 | yes |
| fruits1024_1024x1024 | 113.15 | 89.72 | 8.67 | 27.1 | 115,105 | yes |

Encrypt and decrypt include key setup (`build_params`). Throughput and cycles/byte use encrypt time, 3 bytes per pixel and a 3.2 GHz clock.

## Encryption steps (s)

| Step | fruits_256x256 | fruits512_512x512 | fruits1024_1024x1024 |
| :--- | ---: | ---: | ---: |
| 1. Inter-channel mixing | 1.069 | 4.302 | 17.518 |
| 2. Mix rows | 0.537 | 2.214 | 8.828 |
| 3. Arnold cat map | 0.244 | 1.050 | 5.580 |
| 4. Spiral mixing | 2.164 | 8.681 | 35.269 |
| 5. DNA encoding | 0.294 | 1.079 | 4.420 |
| 6. DNA substitution | 1.730 | 6.918 | 27.951 |
| 7. DNA decoding | 0.187 | 0.731 | 3.028 |
| Back to matrix | 0.024 | 0.103 | 0.405 |
| **Sum of steps** | **6.249** | **25.078** | **103.000** |

Steps exclude key setup. Steps 5 to 7 include building Python lists of DNA strings, which a Rust port will not need.

## Share of step time

| Step | fruits_256x256 | fruits512_512x512 | fruits1024_1024x1024 |
| :--- | ---: | ---: | ---: |
| 1. Inter-channel mixing | 17.1% | 17.2% | 17.0% |
| 2. Mix rows | 8.6% | 8.8% | 8.6% |
| 3. Arnold cat map | 3.9% | 4.2% | 5.4% |
| 4. Spiral mixing | 34.6% | 34.6% | 34.2% |
| 5. DNA encoding | 4.7% | 4.3% | 4.3% |
| 6. DNA substitution | 27.7% | 27.6% | 27.1% |
| 7. DNA decoding | 3.0% | 2.9% | 2.9% |

## Files

| File | In git | Contents |
| :--- | :--- | :--- |
| `timings.json` | yes | raw median timings |
| `commit.txt`, `cpu.txt`, `requirements.lock` | yes | environment |
| `<image>_<h>x<w>.npz` | no (local) | input, maps, every step output, cipher, decrypted |
