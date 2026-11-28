# Rust port benchmarks

Timings of the Rust `dna_core` extension against the Python baseline in [`baseline/`](../baseline/README.md). Every Rust step is fed the saved Python input and its output is checked against the saved Python output.

All outputs match the Python baseline byte for byte: **yes**.

## Environment

| Item | Value |
| :--- | :--- |
| Machine | macOS 26.5.2 (arm64), Apple M1, on AC power |
| Python | 3.11.5 |
| Rust build | `maturin develop --release`, single thread |
| Runs | median of 5 per measurement |
| Python timings | from `baseline/timings.json` (median of 5) |

Times depend on the machine. Compare only results taken on the same machine.

## Full chains (all 3 channels, excluding key setup)

| Image | Python encrypt | Rust encrypt | Speedup | Python decrypt | Rust decrypt | Speedup | Key setup (Python) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| fruits_256x256 | 6.22 s | 42.0 ms | 148× | 4.81 s | 39.5 ms | 122× | 0.57 s |
| fruits512_512x512 | 24.97 s | 294.8 ms | 85× | 19.70 s | 286.3 ms | 69× | 2.10 s |
| fruits1024_1024x1024 | 102.59 s | 2.25 s | 46× | 81.05 s | 2.24 s | 36× | 8.67 s |

Python encrypt is the sum of its 7 step timings. Python decrypt is the measured total minus key setup. Key setup (`build_params`) is not ported yet and runs in Python for both.

ACM is 94% of the Rust encryption time at fruits1024_1024x1024: it repeats its swaps k times (k = largest prime below half the side, 509 at 1024), so it is the step to optimise next.

## Forward steps (all 3 channels)

Python ACM is the existing Numba version; every other Python step is pure Python.

### fruits_256x256

| Step | Python | Rust | Speedup |
| :--- | ---: | ---: | ---: |
| `inter_mix` | 1.069 s | 0.1 ms | 11,309× |
| `mix_rows` | 0.537 s | 0.8 ms | 642× |
| `apply_acm` | 0.244 s | 32.7 ms | 7× |
| `spiral_mixing` | 2.164 s | 4.7 ms | 463× |
| `dna_encode` | 0.294 s | 0.7 ms | 422× |
| `dna_substitute` | 1.730 s | 1.9 ms | 922× |
| `dna_decode` | 0.187 s | 0.8 ms | 247× |

### fruits512_512x512

| Step | Python | Rust | Speedup |
| :--- | ---: | ---: | ---: |
| `inter_mix` | 4.302 s | 0.3 ms | 12,365× |
| `mix_rows` | 2.214 s | 3.2 ms | 698× |
| `apply_acm` | 1.050 s | 257.3 ms | 4× |
| `spiral_mixing` | 8.681 s | 18.7 ms | 464× |
| `dna_encode` | 1.079 s | 2.8 ms | 380× |
| `dna_substitute` | 6.918 s | 7.6 ms | 916× |
| `dna_decode` | 0.731 s | 3.0 ms | 242× |

### fruits1024_1024x1024

| Step | Python | Rust | Speedup |
| :--- | ---: | ---: | ---: |
| `inter_mix` | 17.518 s | 1.4 ms | 12,555× |
| `mix_rows` | 8.828 s | 13.0 ms | 678× |
| `apply_acm` | 5.580 s | 2.11 s | 3× |
| `spiral_mixing` | 35.269 s | 75.7 ms | 466× |
| `dna_encode` | 4.420 s | 11.6 ms | 383× |
| `dna_substitute` | 27.951 s | 30.4 ms | 920× |
| `dna_decode` | 3.028 s | 12.2 ms | 248× |

## Reverse steps, Rust only (all 3 channels)

The baseline timed Python decryption only as a whole, so there is no per-step Python column.

| Step | fruits_256x256 | fruits512_512x512 | fruits1024_1024x1024 |
| :--- | ---: | ---: | ---: |
| `dna_rev_substitute` | 1.9 ms | 7.5 ms | 30.0 ms |
| `rev_spiral_mixing` | 3.5 ms | 13.2 ms | 52.9 ms |
| `rev_apply_acm` | 33.0 ms | 257.9 ms | 2.10 s |
| `rev_mix_rows` | 0.2 ms | 0.8 ms | 3.2 ms |
| `rev_inter_mix` | 0.1 ms | 0.5 ms | 1.8 ms |

## How to read the speedups

- Every step except ACM is compared with pure Python loops, so speedups are in the hundreds or thousands.
- ACM is compared with the existing Numba version, which is already compiled, so the gain there is a few times, not hundreds.
- DNA steps in Python also build lists of strings, which Rust does not need.
- Rust times include converting arrays between NumPy and Rust.

## Reproduce

```bash
make baseline IMAGES="images/fruits.jpg images/fruits512.jpg images/fruits1024.jpg"
make rust-build
make rust-bench
```
