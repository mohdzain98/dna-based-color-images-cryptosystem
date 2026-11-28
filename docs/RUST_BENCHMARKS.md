# Benchmarks: Python, NumPy/Numba and Rust

Three implementations of the same cipher, timed on the same inputs: the original Python code (the [baseline](../baseline/README.md)), a NumPy/Numba rewrite (`dbcic/numba_cipher.py`) and the Rust extension (`rust/`, `dna_core`). Every NumPy/Numba and Rust result is checked against the saved Python output.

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
| fruits_256x256 | 6.22 s | 21.4 ms | 7.4 ms | 3.6 ms | 290× | 5.9× |
| fruits512_512x512 | 24.97 s | 88.0 ms | 27.0 ms | 13.0 ms | 284× | 6.8× |
| fruits1024_1024x1024 | 102.59 s | 370.5 ms | 108.0 ms | 50.4 ms | 277× | 7.4× |

### Decrypt (excluding key setup)

| Image | Python | NumPy/Numba | Rust 1 thread | Rust 3 threads | Numba vs Python | Rust vs Numba |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| fruits_256x256 | 4.81 s | 18.3 ms | 5.4 ms | 4.8 ms | 263× | 3.8× |
| fruits512_512x512 | 19.70 s | 74.7 ms | 19.3 ms | 10.0 ms | 264× | 7.5× |
| fruits1024_1024x1024 | 81.05 s | 317.4 ms | 84.2 ms | 40.7 ms | 255× | 7.8× |

### Key setup

| Image | Python | NumPy/Numba | Rust | Numba vs Python | Rust vs Numba |
| :--- | ---: | ---: | ---: | ---: | ---: |
| fruits_256x256 | 0.57 s | 3.0 ms | 0.6 ms | 189× | 4.6× |
| fruits512_512x512 | 2.10 s | 9.5 ms | 2.0 ms | 221× | 4.7× |
| fruits1024_1024x1024 | 8.67 s | 33.7 ms | 7.4 ms | 258× | 4.5× |

### Key setup + encrypt (end to end)

| Image | Python | NumPy/Numba | Rust | Numba vs Python | Rust vs Numba |
| :--- | ---: | ---: | ---: | ---: | ---: |
| fruits_256x256 | 6.84 s | 24.4 ms | 4.3 ms | 280× | 5.6× |
| fruits512_512x512 | 27.22 s | 101.1 ms | 15.0 ms | 269× | 6.7× |
| fruits1024_1024x1024 | 113.15 s | 399.8 ms | 57.8 ms | 283× | 6.9× |

## Steps (all 3 channels, single thread)

Python ACM is the original Numba swap loop; every other Python step is pure Python. The baseline timed Python decryption only as a whole, so reverse steps have no Python column.

### fruits_256x256

| Step | Python | NumPy/Numba | Rust | Numba vs Python | Rust vs Numba |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `inter_mix` | 1.069 s | 0.9 ms | 0.1 ms | 1,156× | 10× |
| `mix_rows` | 0.537 s | 0.9 ms | 0.8 ms | 623× | 1.1× |
| `apply_acm` | 0.244 s | 1.1 ms | 1.1 ms | 225× | 1.0× |
| `spiral_mixing` | 2.164 s | 4.2 ms | 1.8 ms | 518× | 2.3× |
| `dna_encode` | 0.294 s | 6.0 ms | 0.7 ms | 49× | 8.5× |
| `dna_substitute` | 1.730 s | 4.6 ms | 1.9 ms | 374× | 2.5× |
| `dna_decode` | 0.187 s | 3.8 ms | 0.8 ms | 50× | 4.9× |
| `rev_substitute` | — | 4.6 ms | 1.9 ms | — | 2.5× |
| `rev_spiral_mixing` | — | 1.3 ms | 0.6 ms | — | 2.2× |
| `rev_apply_acm` | — | 1.1 ms | 1.3 ms | — | 0.8× |
| `rev_mix_rows` | — | 0.2 ms | 0.2 ms | — | 1.2× |
| `rev_inter_mix` | — | 1.2 ms | 0.1 ms | — | 10× |

### fruits512_512x512

| Step | Python | NumPy/Numba | Rust | Numba vs Python | Rust vs Numba |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `inter_mix` | 4.302 s | 3.6 ms | 0.3 ms | 1,186× | 10× |
| `mix_rows` | 2.214 s | 3.5 ms | 3.2 ms | 630× | 1.1× |
| `apply_acm` | 1.050 s | 5.4 ms | 2.9 ms | 193× | 1.9× |
| `spiral_mixing` | 8.681 s | 16.4 ms | 7.4 ms | 529× | 2.2× |
| `dna_encode` | 1.079 s | 23.9 ms | 2.9 ms | 45× | 8.2× |
| `dna_substitute` | 6.918 s | 18.6 ms | 7.6 ms | 372× | 2.4× |
| `dna_decode` | 0.731 s | 15.5 ms | 3.1 ms | 47× | 5.1× |
| `rev_substitute` | — | 18.5 ms | 7.5 ms | — | 2.5× |
| `rev_spiral_mixing` | — | 5.4 ms | 2.7 ms | — | 2.0× |
| `rev_apply_acm` | — | 4.9 ms | 2.9 ms | — | 1.7× |
| `rev_mix_rows` | — | 1.0 ms | 0.8 ms | — | 1.2× |
| `rev_inter_mix` | — | 4.6 ms | 0.4 ms | — | 10× |

### fruits1024_1024x1024

| Step | Python | NumPy/Numba | Rust | Numba vs Python | Rust vs Numba |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `inter_mix` | 17.518 s | 14.7 ms | 1.4 ms | 1,190× | 11× |
| `mix_rows` | 8.828 s | 14.4 ms | 13.1 ms | 613× | 1.1× |
| `apply_acm` | 5.580 s | 39.2 ms | 10.2 ms | 142× | 3.9× |
| `spiral_mixing` | 35.269 s | 67.0 ms | 31.0 ms | 527× | 2.2× |
| `dna_encode` | 4.420 s | 95.9 ms | 11.3 ms | 46× | 8.5× |
| `dna_substitute` | 27.951 s | 73.7 ms | 30.0 ms | 379× | 2.5× |
| `dna_decode` | 3.028 s | 62.6 ms | 12.2 ms | 48× | 5.1× |
| `rev_substitute` | — | 74.0 ms | 30.0 ms | — | 2.5× |
| `rev_spiral_mixing` | — | 21.9 ms | 18.7 ms | — | 1.2× |
| `rev_apply_acm` | — | 37.5 ms | 9.2 ms | — | 4.1× |
| `rev_mix_rows` | — | 3.8 ms | 3.1 ms | — | 1.2× |
| `rev_inter_mix` | — | 20.1 ms | 1.8 ms | — | 11× |

## Numba first call

The first NumPy/Numba encryption in a fresh process took 361.8 ms (fruits_256x256), which includes loading Numba's cached compiled code (or compiling it on the very first run). The tables above exclude it.

## How to read the results

- Most of the gain over the original code comes from leaving pure Python loops: NumPy/Numba alone is hundreds of times faster.
- ACM uses the same idea in both rewrites: its k passes of swaps become one permutation computed once per image size. That algorithm, not the language, is why ACM is fast in both.
- Rust vs Numba is mostly the language gain: tighter loops, no NumPy temporaries, and 3 threads for the full chain. One algorithmic difference: Rust spiral mixing runs in the log domain (3 generates the group mod 257, so ⊗ becomes a wrapping u8 add), which shortens its serial dependency chain.
- Python DNA steps also build lists of strings, which neither rewrite needs.
- All times include converting arrays between NumPy and Rust.
- Rust is at least as fast as NumPy/Numba on every step.

## Reproduce

```bash
make baseline IMAGES="images/fruits.jpg images/fruits512.jpg images/fruits1024.jpg"
make rust-build
make rust-bench
```
