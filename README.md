# Design of DNA based Color Images Cryptosystem

## Introduction

DNA based color images refer to the encoding of the color images into DNA sequences called as DNA computing.
The basic idea behind DNA computing is that DNA can be used to store and process information in a way that is similar to how a computer uses binary digits (bits) to represent data.
Instead of representing images using traditional pixel values the image data is converted into a sequence of DNA nucleotides(Adenine-A, Thymine-T, Cytosine-C and Guanine-G).
For each color channel i.e. RGB of pixel might be represented by a certain DNA bases or combination of bases.
<strong>Overview of Conversion</strong>- The pixel value 0-255 can be converted into DNA sequence. Using a set of predefined rules we can map every two bit of a 8 bit binary sequence to one of the DNA nucleotides.

## The Proposed Cryptosystem

The cryptosystem makes use of six 2D-Multiple Collapse Chaotic Maps, which are produced by the Key Scheduling Algorithm from a 240-symmetric key. The first stage involves intermixing of channels of the image then utilising the proposed operator ⊗ to operate the rows of the intermixed images with the initial array. Using a modified version of Arnold's Cat Map [10], which can be applied to both square and rectangular images, the pixels of the composite image are jumbled. The suggested operator is then used to further mix the pixels in the directions of forward spiral row, forward spiral column, reverse spiral row, and reverse spiral column. These keyless procedures are necessary to eliminate the link between pixels and the image's visual perception. Lastly, a non-linear layer has been added by combining the suggested operator with the idea of DNA cryptography. One of the eight encoding principle identified by the rule chart is applied to the mixed image that was obtained in the preceding phases, converting it into a sequence of DNA nucleotides. At this stage DNA encoded image is obtained and these encodings are further substituted using proposed operator with the substitution map. Lastly, one of the eight DNA decoding guidelines identified by a different rule chart is applied to decode the substituted DNA sequences.

## Encryption Algorithm Flow Chart

<img src="images/efchart.jpg" alt="echart"/>

## Encryption Process

1. Inter Channel Mixing
2. Mix rows with Initial Vector
3. Arnold Cat Map algorithm
4. Spiral Mixing in four different directions
5. DNA Encoding
6. DNA Substitution
7. DNA Decoding
8. Final cipher image

## Decryption

Reverse of Encryption procedure.

## Experimental Results and Analysis

### Metrics

1. Key Space and Key Sensitivity.
2. Histogram Analysis
3. Variance Analysis
4. chi Square Analysis
5. Entropy Analysis
6. Correlation Analysis
7. NPCR and UACI
8. PSNR
9. Comparative Analysis with other operator and Referenced Present Cryptosystems.

## Set up and Getting Started

1. Clone the repository and set it up (needs Python 3.10 or 3.11; Rust is optional):

   ```bash
   git clone https://github.com/mohdzain98/dna-based-color-images-cryptosystem.git
   cd dna-based-color-images-cryptosystem
   make setup
   ```

   This creates `.venv`, installs the requirements and the pre-commit hook, and builds the Rust extension when Rust is installed. Run `make help` to see every command.

2. Install the `dbcic` package and command (local only, not on PyPI):

   ```bash
   make package   # pip install -e . plus the Rust core (maturin develop --release)
   ```

   Without Rust, use `pip install -e .` instead and the `python` or `numba` backend.

3. Running the cryptosystem
   - Command line (activate `.venv` first, or call `.venv/bin/dbcic`):

     ```bash
     dbcic --help                                                     # all commands, backends and examples

     dbcic encrypt images/fruits.jpg  -o outputs/fruits_cipher.png   # writes outputs/fruits_cipher.key
     dbcic decrypt outputs/fruits_cipher.png  -k outputs/fruits_cipher.key  -o fruits_decrypted.png

     dbcic encrypt images/fruits.jpg  --backend numba                # NumPy/Numba, no Rust needed
     dbcic encrypt images/fruits.jpg  --backend rust                 # Rust core, fastest
     ```

     | Backend                | Flag              | Needs                               |
     | :--------------------- | :---------------- | :---------------------------------- |
     | Python (original code) | none, the default | nothing extra                       |
     | NumPy/Numba            | `--backend numba` | nothing extra                       |
     | Rust                   | `--backend rust`  | `make package` or `make rust-build` |

     With `-k my.key`, encrypt uses that key file, or creates it with a new random key if it does not exist yet; keep it, decrypt needs it. Save ciphers as `.png` (lossless); lossy formats such as `.jpg` are rejected because the cipher could not be decrypted. Problems are reported as a short message with a hint, not a traceback.

     All backends give byte-identical ciphers and decrypt each other's. A progress bar shows each cipher step as it runs (`--no-progress` hides it, `-v` shows the internal log messages). Images must be square with an even side (e.g. 256x256, 512x512); other shapes are rejected with an error. Without the installed command, use `python -m dbcic` instead of `dbcic`.
   - Python: `from dbcic.pipeline import encrypt_image, decrypt_image` (backends `"rust"`, `"python"` and `"numba"`).
   - Notebooks: open `notebooks/cryptosystem.ipynb`, select an image from `images/` and run all cells. Results are saved under `outputs/`.

4. Running the tests

   ```bash
   make test
   ```

## Project Structure

```
├── dbcic/                     # the Python package (installable with `make package`)
│   ├── cryptosystem.py        # Cryptosystem, Encryption, Decryption
│   ├── pipeline.py            # key -> parameters, encrypt_image / decrypt_image
│   ├── __main__.py            # CLI (`dbcic` command)
│   ├── numba_cipher.py        # NumPy/Numba version of the cipher
│   ├── stages.py              # the cipher as named steps, for the progress bar
│   ├── logger.py              # shared logging (DNA_DEBUG, DNA_PRINT_ENABLED)
│   └── analysis/
│       ├── metrics.py         # histogram, entropy, chi-square, correlation, PSNR
│       ├── differential.py    # NPCR, UACI
│       ├── nist.py            # NIST SP 800-22 randomness tests
│       ├── chaos.py           # 2D-MCCM bifurcation, phase, Lyapunov
│       └── performance.py     # encryption speed and cycles per byte
├── rust/                      # dna_core: Rust port of the cipher steps (PyO3 + maturin)
│   └── src/                   # operator, mixing, acm, spiral, dna, bindings
├── notebooks/                 # experiments and result generation
├── tests/                     # pytest suite (incl. Rust vs Python checks)
├── scripts/                   # baseline capture, benchmarks, LOC and language stats
├── baseline/                  # Python reference timings (outputs .npz kept local)
├── docs/RUST_BENCHMARKS.md    # detailed Rust vs Python timings
├── images/  outputs/
├── Makefile                   # make help lists all tasks
└── pyproject.toml
```

## Rust Core

Key setup and every cipher step, forward and reverse, are also implemented in Rust (`rust/`, exposed to Python as `dna_core`). Each Rust step is checked against the saved Python output and matches it byte for byte, and one `dna_core.encrypt` / `decrypt` call runs the whole cipher with the three colour channels in parallel.

```bash
make rust-build   # build dna_core into .venv (release)
make rust-test    # Rust unit tests
make rust-bench   # timings vs the Python baseline

dbcic encrypt images/fruits.jpg  --backend rust    # Rust core
dbcic encrypt images/fruits.jpg  --backend numba   # NumPy/Numba, same cipher
```

A NumPy/Numba rewrite (`dbcic/numba_cipher.py`, `--backend numba`) gives the same outputs and is the fair comparison for Rust. Full chain, 1024x1024 image, Apple M1:

|                     |  Python | NumPy/Numba | Rust, 1 thread | Rust, 3 threads | Rust vs Python |
| :------------------ | ------: | ----------: | -------------: | --------------: | -------------: |
| Encrypt             | 102.6 s |      371 ms |         108 ms |           50 ms |         2,036x |
| Decrypt             |  81.1 s |      317 ms |          84 ms |           41 ms |         1,991x |
| Key setup + encrypt | 113.2 s |      400 ms |                |           58 ms |         1,958x |

Most of the gain over the original code comes from leaving pure Python loops (NumPy/Numba is about 270x faster); Rust adds about 3.4x single-threaded and 7x with one thread per colour channel. The Arnold cat map step runs as one precomputed permutation in both rewrites. Per-step timings for all image sizes are in [docs/RUST_BENCHMARKS.md](docs/RUST_BENCHMARKS.md).

## Acknowledgements

Special thanks to researchers in cryptography whose work inspired this research.

## Detailed Outputs

See various metrics output values <a href="https://mohdzain.com/blogs/color-images-cryptosystem" target="_blank" >here</a>

## License and citation
Code: MIT License. Paper: CC BY-NC-ND 4.0.
Test images belong to their respective owners.

Bhaya, C., Zain, M. & Singh, A. K. A DNA-based color image cryptosystem
using chaotic maps, spiral mixing and non-linear binary operator.
Sci Rep 15, 33813 (2025). https://doi.org/10.1038/s41598-025-04021-4

> <sub>**Why Rust:** the cipher's per-pixel loops are slow in Python; the Rust core runs the same algorithm with byte-identical output, encrypting a 1024x1024 image in 50 ms instead of 102.6 s, about 3.4x faster than a NumPy/Numba version on one thread. Details: [docs/RUST_BENCHMARKS.md](docs/RUST_BENCHMARKS.md).</sub>
