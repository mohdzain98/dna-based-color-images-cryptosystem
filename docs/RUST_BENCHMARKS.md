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
| fruits_256x256 | 6.22 s | 10.4 ms | 4.6 ms | 601× | 1,343× |
| fruits512_512x512 | 24.97 s | 37.4 ms | 16.3 ms | 668× | 1,530× |
| fruits1024_1024x1024 | 102.59 s | 148.9 ms | 64.1 ms | 689× | 1,601× |

### Decrypt

| Image | Python | Rust 1 thread | Rust 3 threads | Speedup 1 | Speedup 3 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| fruits_256x256 | 4.81 s | 7.8 ms | 3.6 ms | 614× | 1,334× |
| fruits512_512x512 | 19.70 s | 29.1 ms | 13.6 ms | 677× | 1,449× |
| fruits1024_1024x1024 | 81.05 s | 113.7 ms | 50.5 ms | 713× | 1,604× |

Python encrypt is the sum of its 7 step timings; Python decrypt is the measured total minus key setup. With 3 threads each colour channel runs on its own core after inter-channel mixing; the output is identical.

### Key setup (`dna_core.derive_keys` vs `build_params`)

Deriving the IV, rule maps and DSM from the key. Rust reproduces Python's floating-point and Decimal rounding exactly, so all values are identical.

| Image | Python | Rust | Speedup |
| :--- | ---: | ---: | ---: |
| fruits_256x256 | 0.57 s | 0.6 ms | 974× |
| fruits512_512x512 | 2.10 s | 2.0 ms | 1,036× |
| fruits1024_1024x1024 | 8.67 s | 7.2 ms | 1,200× |

### End to end encryption (key setup + encrypt, 3 threads)

What `encrypt_image(..., backend='rust')` does, against Python's measured total.

| Image | Python | Rust | Speedup |
| :--- | ---: | ---: | ---: |
| fruits_256x256 | 6.84 s | 5.0 ms | 1,377× |
| fruits512_512x512 | 27.22 s | 18.7 ms | 1,459× |
| fruits1024_1024x1024 | 113.15 s | 71.8 ms | 1,577× |

ACM repeats (N-1)² swaps k times per channel (k = largest prime below half the side, 509 at 1024). Rust turns those swaps into one permutation (k passes by repeated squaring), computed once per image size and applied to each channel as a parallel gather, with identical output. ACM is now 7% of the single-thread Rust encryption at fruits1024_1024x1024.

## Forward steps (all 3 channels)

Python ACM is the existing Numba version; every other Python step is pure Python.

### fruits_256x256

| Step | Python | Rust | Speedup |
| :--- | ---: | ---: | ---: |
| `inter_mix` | 1.069 s | 0.3 ms | 3,516× |
| `mix_rows` | 0.537 s | 1.3 ms | 423× |
| `apply_acm` | 0.244 s | 2.4 ms | 101× |
| `spiral_mixing` | 2.164 s | 4.9 ms | 441× |
| `dna_encode` | 0.294 s | 0.6 ms | 462× |
| `dna_substitute` | 1.730 s | 1.9 ms | 932× |
| `dna_decode` | 0.187 s | 0.8 ms | 242× |

### fruits512_512x512

| Step | Python | Rust | Speedup |
| :--- | ---: | ---: | ---: |
| `inter_mix` | 4.302 s | 0.3 ms | 12,360× |
| `mix_rows` | 2.214 s | 3.2 ms | 689× |
| `apply_acm` | 1.050 s | 2.4 ms | 442× |
| `spiral_mixing` | 8.681 s | 18.7 ms | 464× |
| `dna_encode` | 1.079 s | 2.4 ms | 441× |
| `dna_substitute` | 6.918 s | 7.1 ms | 976× |
| `dna_decode` | 0.731 s | 3.0 ms | 247× |

### fruits1024_1024x1024

| Step | Python | Rust | Speedup |
| :--- | ---: | ---: | ---: |
| `inter_mix` | 17.518 s | 1.4 ms | 12,591× |
| `mix_rows` | 8.828 s | 12.7 ms | 693× |
| `apply_acm` | 5.580 s | 10.4 ms | 538× |
| `spiral_mixing` | 35.269 s | 75.2 ms | 469× |
| `dna_encode` | 4.420 s | 9.8 ms | 452× |
| `dna_substitute` | 27.951 s | 28.3 ms | 988× |
| `dna_decode` | 3.028 s | 11.8 ms | 256× |

## Reverse steps, Rust only (all 3 channels)

The baseline timed Python decryption only as a whole, so there is no per-step Python column.

| Step | fruits_256x256 | fruits512_512x512 | fruits1024_1024x1024 |
| :--- | ---: | ---: | ---: |
| `dna_rev_substitute` | 1.8 ms | 7.0 ms | 28.2 ms |
| `rev_spiral_mixing` | 3.5 ms | 13.2 ms | 52.5 ms |
| `rev_apply_acm` | 1.4 ms | 2.4 ms | 8.5 ms |
| `rev_mix_rows` | 0.2 ms | 0.8 ms | 3.1 ms |
| `rev_inter_mix` | 0.1 ms | 0.4 ms | 1.8 ms |

## How to read the speedups

- Every step except ACM is compared with pure Python loops, so speedups are in the hundreds or thousands.
- ACM is compared with the existing Numba version, which is already compiled; its large gain comes from the permutation algorithm, not from Rust itself.
- DNA steps in Python also build lists of strings, which Rust does not need.
- Rust times include converting arrays between NumPy and Rust.

## Reproduce

```bash
make baseline IMAGES="images/fruits.jpg images/fruits512.jpg images/fruits1024.jpg"
make rust-build
make rust-bench
```
