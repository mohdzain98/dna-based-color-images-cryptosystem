# Benchmarks: Python, NumPy/Numba and Rust

Three implementations of the same cipher, timed on the same inputs: the original Python code (the [baseline](../baseline/README.md)), a NumPy/Numba rewrite (`src/numba_cipher.py`) and the Rust extension (`rust/`, `dna_core`). Every NumPy/Numba and Rust result is checked against the saved Python output.

All outputs match the Python baseline byte for byte: **yes**.

## Environment

| Item | Value |
| :--- | :--- |
| Machine | macOS 26.5.2 (arm64), Apple M1, on AC power |
| Python | 3.11.5, NumPy 1.25.2, Numba 0.61.2 |
| Rust build | `maturin develop --release` |
| Threads | Python and NumPy/Numba: 1. Rust: 1, and 3 for full chains (one per channel) |
| Runs | median of 5 after one warm-up call |
| Python timings | from `baseline/timings.json` (median of 5) |

Times depend on the machine. Compare only results taken on the same machine.

## Full chains

Python encrypt is the sum of its 7 step timings; Python decrypt is the measured total minus key setup. *Numba vs Python* is the gain from NumPy and Numba alone; *Rust vs Numba* is the gain Rust adds over that (3 threads where shown).

### Encrypt (excluding key setup)

| Image | Python | NumPy/Numba | Rust 1 thread | Rust 3 threads | Numba vs Python | Rust vs Numba |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| fruits_256x256 | 6.22 s | 21.4 ms | 9.8 ms | 4.6 ms | 291× | 4.6× |
| fruits512_512x512 | 24.97 s | 86.4 ms | 37.2 ms | 16.5 ms | 289× | 5.2× |
| fruits1024_1024x1024 | 102.59 s | 373.1 ms | 151.2 ms | 64.6 ms | 275× | 5.8× |

### Decrypt (excluding key setup)

| Image | Python | NumPy/Numba | Rust 1 thread | Rust 3 threads | Numba vs Python | Rust vs Numba |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| fruits_256x256 | 4.81 s | 19.0 ms | 8.0 ms | 3.8 ms | 253× | 5.0× |
| fruits512_512x512 | 19.70 s | 73.7 ms | 28.9 ms | 12.9 ms | 267× | 5.7× |
| fruits1024_1024x1024 | 81.05 s | 319.6 ms | 116.5 ms | 50.9 ms | 254× | 6.3× |

### Key setup

| Image | Python | NumPy/Numba | Rust | Numba vs Python | Rust vs Numba |
| :--- | ---: | ---: | ---: | ---: | ---: |
| fruits_256x256 | 0.57 s | 3.1 ms | 0.6 ms | 180× | 5.5× |
| fruits512_512x512 | 2.10 s | 9.5 ms | 2.0 ms | 221× | 4.8× |
| fruits1024_1024x1024 | 8.67 s | 34.5 ms | 7.4 ms | 251× | 4.7× |

### Key setup + encrypt (end to end)

| Image | Python | NumPy/Numba | Rust | Numba vs Python | Rust vs Numba |
| :--- | ---: | ---: | ---: | ---: | ---: |
| fruits_256x256 | 6.84 s | 24.8 ms | 5.2 ms | 275× | 4.8× |
| fruits512_512x512 | 27.22 s | 95.5 ms | 18.5 ms | 285× | 5.2× |
| fruits1024_1024x1024 | 113.15 s | 416.0 ms | 96.3 ms | 272× | 4.3× |

## Steps (all 3 channels, single thread)

Python ACM is the original Numba swap loop; every other Python step is pure Python. The baseline timed Python decryption only as a whole, so reverse steps have no Python column.

### fruits_256x256

| Step | Python | NumPy/Numba | Rust | Numba vs Python | Rust vs Numba |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `inter_mix` | 1.069 s | 0.9 ms | 0.1 ms | 1,174× | 11× |
| `mix_rows` | 0.537 s | 0.8 ms | 0.8 ms | 647× | 1.0× |
| `apply_acm` | 0.244 s | 1.1 ms | 1.3 ms | 228× | 0.8× |
| `spiral_mixing` | 2.164 s | 4.1 ms | 4.7 ms | 529× | 0.9× |
| `dna_encode` | 0.294 s | 5.9 ms | 0.6 ms | 50× | 9.5× |
| `dna_substitute` | 1.730 s | 4.6 ms | 1.8 ms | 376× | 2.6× |
| `dna_decode` | 0.187 s | 3.8 ms | 0.7 ms | 49× | 5.1× |
| `rev_substitute` | — | 4.6 ms | 1.8 ms | — | 2.5× |
| `rev_spiral_mixing` | — | 1.3 ms | 3.3 ms | — | 0.4× |
| `rev_apply_acm` | — | 1.1 ms | 1.3 ms | — | 0.8× |
| `rev_mix_rows` | — | 0.2 ms | 0.2 ms | — | 1.2× |
| `rev_inter_mix` | — | 1.1 ms | 0.1 ms | — | 10.0× |

### fruits512_512x512

| Step | Python | NumPy/Numba | Rust | Numba vs Python | Rust vs Numba |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `inter_mix` | 4.302 s | 3.6 ms | 0.3 ms | 1,181× | 10× |
| `mix_rows` | 2.214 s | 3.4 ms | 3.2 ms | 649× | 1.1× |
| `apply_acm` | 1.050 s | 5.0 ms | 2.5 ms | 212× | 2.0× |
| `spiral_mixing` | 8.681 s | 16.6 ms | 18.6 ms | 523× | 0.9× |
| `dna_encode` | 1.079 s | 23.8 ms | 2.4 ms | 45× | 9.9× |
| `dna_substitute` | 6.918 s | 18.6 ms | 7.1 ms | 372× | 2.6× |
| `dna_decode` | 0.731 s | 15.4 ms | 3.0 ms | 47× | 5.2× |
| `rev_substitute` | — | 18.6 ms | 7.1 ms | — | 2.6× |
| `rev_spiral_mixing` | — | 5.5 ms | 13.2 ms | — | 0.4× |
| `rev_apply_acm` | — | 5.2 ms | 2.5 ms | — | 2.1× |
| `rev_mix_rows` | — | 1.0 ms | 0.8 ms | — | 1.2× |
| `rev_inter_mix` | — | 4.7 ms | 0.4 ms | — | 10× |

### fruits1024_1024x1024

| Step | Python | NumPy/Numba | Rust | Numba vs Python | Rust vs Numba |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `inter_mix` | 17.518 s | 14.6 ms | 1.4 ms | 1,200× | 10× |
| `mix_rows` | 8.828 s | 13.8 ms | 13.7 ms | 639× | 1.0× |
| `apply_acm` | 5.580 s | 38.8 ms | 13.3 ms | 144× | 2.9× |
| `spiral_mixing` | 35.269 s | 67.0 ms | 75.8 ms | 526× | 0.9× |
| `dna_encode` | 4.420 s | 95.8 ms | 10.0 ms | 46× | 9.6× |
| `dna_substitute` | 27.951 s | 73.7 ms | 29.1 ms | 379× | 2.5× |
| `dna_decode` | 3.028 s | 62.5 ms | 11.9 ms | 48× | 5.2× |
| `rev_substitute` | — | 73.7 ms | 28.2 ms | — | 2.6× |
| `rev_spiral_mixing` | — | 21.8 ms | 53.4 ms | — | 0.4× |
| `rev_apply_acm` | — | 40.2 ms | 9.3 ms | — | 4.3× |
| `rev_mix_rows` | — | 3.8 ms | 3.2 ms | — | 1.2× |
| `rev_inter_mix` | — | 19.8 ms | 1.8 ms | — | 11× |

## Numba first call

The first NumPy/Numba encryption in a fresh process took 499.2 ms (fruits_256x256), which includes loading Numba's cached compiled code (or compiling it on the very first run). The tables above exclude it.

## How to read the results

- Most of the gain over the original code comes from leaving pure Python loops: NumPy/Numba alone is hundreds of times faster.
- ACM uses the same idea in both rewrites: its k passes of swaps become one permutation computed once per image size. That algorithm, not the language, is why ACM is fast in both.
- Rust vs Numba is the language gain: tighter loops, no NumPy temporaries, and 3 threads for the full chain.
- Python DNA steps also build lists of strings, which neither rewrite needs.
- All times include converting arrays between NumPy and Rust.
- Numba is faster than single-thread Rust on `spiral_mixing` (67.0 ms vs 75.8 ms), `rev_spiral_mixing` (21.8 ms vs 53.4 ms) at fruits1024_1024x1024. The Rust spiral port checks every index Python-style through a function pointer; that is the next thing to optimise in Rust.

## Reproduce

```bash
make baseline IMAGES="images/fruits.jpg images/fruits512.jpg images/fruits1024.jpg"
make rust-build
make rust-bench
```
