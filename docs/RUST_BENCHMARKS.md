# Rust port benchmarks

Timings of the Rust `dna_core` extension against the Python baseline in [`baseline/`](../baseline/README.md). Every Rust step is fed the saved Python input and its output is checked against the saved Python output.

All outputs match the Python baseline byte for byte: **yes**.

## Environment

| Item | Value |
| :--- | :--- |
| Machine | macOS 26.5.2 (arm64), Apple M1, on AC power |
| Python | 3.11.5 |
| Rust build | `maturin develop --release` |
| Threads | steps: 1; full chains: 1, and 3 (one per channel, rayon) |
| Runs | median of 5 per measurement |
| Python timings | from `baseline/timings.json` (median of 5) |

Times depend on the machine. Compare only results taken on the same machine.

## Full chains (one `dna_core.encrypt` / `decrypt` call, excluding key setup)

### Encrypt

| Image | Python | Rust 1 thread | Rust 3 threads | Speedup 1 | Speedup 3 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| fruits_256x256 | 6.22 s | 41.4 ms | 15.0 ms | 150× | 415× |
| fruits512_512x512 | 24.97 s | 294.4 ms | 105.3 ms | 85× | 237× |
| fruits1024_1024x1024 | 102.59 s | 2.29 s | 823.8 ms | 45× | 125× |

### Decrypt

| Image | Python | Rust 1 thread | Rust 3 threads | Speedup 1 | Speedup 3 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| fruits_256x256 | 4.81 s | 39.6 ms | 14.3 ms | 122× | 336× |
| fruits512_512x512 | 19.70 s | 287.0 ms | 102.0 ms | 69× | 193× |
| fruits1024_1024x1024 | 81.05 s | 2.24 s | 794.5 ms | 36× | 102× |

Python encrypt is the sum of its 7 step timings; Python decrypt is the measured total minus key setup. With 3 threads each colour channel runs on its own core after inter-channel mixing; the output is identical.

### Key setup (Python, not ported)

Deriving the IV, rule maps and DSM from the key (`build_params`) still runs in Python for both backends, so with the Rust backend it is now most of an end-to-end call.

| Image | Key setup |
| :--- | ---: |
| fruits_256x256 | 0.57 s |
| fruits512_512x512 | 2.10 s |
| fruits1024_1024x1024 | 8.67 s |

ACM is 92% of the single-thread Rust encryption at fruits1024_1024x1024: it repeats its swaps k times (k = largest prime below half the side, 509 at 1024), so it is the step to optimise next.

## Forward steps (all 3 channels)

Python ACM is the existing Numba version; every other Python step is pure Python.

### fruits_256x256

| Step | Python | Rust | Speedup |
| :--- | ---: | ---: | ---: |
| `inter_mix` | 1.069 s | 0.1 ms | 11,445× |
| `mix_rows` | 0.537 s | 0.8 ms | 647× |
| `apply_acm` | 0.244 s | 34.2 ms | 7× |
| `spiral_mixing` | 2.164 s | 4.7 ms | 460× |
| `dna_encode` | 0.294 s | 0.7 ms | 412× |
| `dna_substitute` | 1.730 s | 1.9 ms | 926× |
| `dna_decode` | 0.187 s | 0.8 ms | 243× |

### fruits512_512x512

| Step | Python | Rust | Speedup |
| :--- | ---: | ---: | ---: |
| `inter_mix` | 4.302 s | 0.3 ms | 12,341× |
| `mix_rows` | 2.214 s | 3.2 ms | 689× |
| `apply_acm` | 1.050 s | 258.7 ms | 4× |
| `spiral_mixing` | 8.681 s | 18.8 ms | 462× |
| `dna_encode` | 1.079 s | 2.8 ms | 383× |
| `dna_substitute` | 6.918 s | 7.7 ms | 902× |
| `dna_decode` | 0.731 s | 3.1 ms | 239× |

### fruits1024_1024x1024

| Step | Python | Rust | Speedup |
| :--- | ---: | ---: | ---: |
| `inter_mix` | 17.518 s | 1.4 ms | 12,399× |
| `mix_rows` | 8.828 s | 13.3 ms | 663× |
| `apply_acm` | 5.580 s | 2.10 s | 3× |
| `spiral_mixing` | 35.269 s | 75.9 ms | 464× |
| `dna_encode` | 4.420 s | 12.0 ms | 369× |
| `dna_substitute` | 27.951 s | 30.1 ms | 929× |
| `dna_decode` | 3.028 s | 12.1 ms | 250× |

## Reverse steps, Rust only (all 3 channels)

The baseline timed Python decryption only as a whole, so there is no per-step Python column.

| Step | fruits_256x256 | fruits512_512x512 | fruits1024_1024x1024 |
| :--- | ---: | ---: | ---: |
| `dna_rev_substitute` | 1.9 ms | 7.5 ms | 30.1 ms |
| `rev_spiral_mixing` | 3.3 ms | 13.3 ms | 53.0 ms |
| `rev_apply_acm` | 32.6 ms | 259.6 ms | 2.14 s |
| `rev_mix_rows` | 0.2 ms | 0.8 ms | 3.2 ms |
| `rev_inter_mix` | 0.1 ms | 0.5 ms | 1.9 ms |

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
