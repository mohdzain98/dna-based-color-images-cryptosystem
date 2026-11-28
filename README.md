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

1. Clone the Repository:

   ```bash
   git clone https://github.com/mohdzain98/dna-based-color-images-cryptosystem.git
   cd dna-based-color-images-cryptosystem

   ```

2. Create Virtual Environment

   ```bash
   python -m venv venv_name

   ```

3. Install Dependencies

   - Windows
     ```bash
     venv/Scripts/activate
     ```
   - Linux/Mac
     ```bash
     source venv/bin/activate
     ```

   ```bash
   pip install -r requirements.txt

   ```

4. Running the cryptosystem
   - Notebooks: open `notebooks/cryptosystem.ipynb`, select an image from `images/` and run all cells. Results are saved under `outputs/`.
   - Command line:

     ```bash
     python -m src encrypt images/fruits.jpg -o outputs/fruits_cipher.png   # writes outputs/fruits_cipher.key
     python -m src decrypt outputs/fruits_cipher.png -k outputs/fruits_cipher.key -o fruits_decrypted.png
     ```

     Add `--backend rust` to either command to use the Rust core (after `make rust-build`).

5. Running the tests

   ```bash
   pytest
   ```

## Project Structure

```
├── src/
│   ├── cryptosystem.py        # Cryptosystem, Encryption, Decryption
│   ├── pipeline.py            # key -> parameters, encrypt_image / decrypt_image
│   ├── __main__.py            # CLI (python -m src)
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

python -m src encrypt images/fruits.jpg --backend rust   # or --backend numba; same cipher
```

A NumPy/Numba rewrite (`src/numba_cipher.py`, `--backend numba`) gives the same outputs and is the fair comparison for Rust. Full chain, 1024x1024 image, Apple M1:

| | Python | NumPy/Numba | Rust, 1 thread | Rust, 3 threads |
| :--- | ---: | ---: | ---: | ---: |
| Encrypt | 102.6 s | 373 ms | 151 ms | 65 ms |
| Decrypt | 81.1 s | 320 ms | 117 ms | 51 ms |
| Key setup + encrypt | 113.2 s | 416 ms | | 96 ms |

Most of the gain over the original code comes from leaving pure Python loops (NumPy/Numba is about 270x faster); Rust adds about 2.5x single-threaded and 6x with one thread per colour channel. The Arnold cat map step runs as one precomputed permutation in both rewrites. Per-step timings for all image sizes are in [docs/RUST_BENCHMARKS.md](docs/RUST_BENCHMARKS.md).

## Contributing

Contributions are welcome! Feel free to fork the repo, open issues, and submit pull requests.

## Acknowledgements

Special thanks to researchers in cryptography whose work inspired this research.

## Detailed Outputs

See various metrics output values <a href="https://mohdzain.com/blogs/color-images-cryptosystem" target="_blank" >here</a>
