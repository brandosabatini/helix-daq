# HelixDAQ: Thermodynamic & Epigenetic Genomic Stream Engine

HelixDAQ is an educational computational-genomics prototype inspired by staged data-acquisition (DAQ) pipelines. It validates DNA sequence records, checks primary/template complementarity, demonstrates template-guided mismatch correction, computes base-frequency Shannon entropy and nearest-neighbour stacking-term sums, explores a clearly labelled CpG/methylation heuristic, and encodes sequences with simple parity checks.

> **Scope:** This is a software/education demonstration, not a validated biological model, variant classifier, diagnostic tool, or clinical system. Bundled sequences are synthetic examples, not reference BRCA1/TP53 or patient sequences. See [Scientific Notes](docs/SCIENTIFIC_NOTES.md).

## Features

- FASTA input with DNA alphabet and record validation.
- Level-1 sequence length and Watson–Crick complement checks.
- Template-guided mismatch repair demonstration (the supplied template is treated as authoritative).
- Shannon entropy over observed A/C/G/T base frequencies.
- DNA nearest-neighbour stacking-term sum using SantaLucia (1998) ΔG°37 parameters; not a complete duplex free-energy calculation.
- Project-defined CpG-density/methylation heuristic, not experimentally calibrated.
- Two-bit nucleotide encoding with XOR parity for detecting some bit errors; not general error correction.
- JSON CLI output, tests, Dockerfile, and GitHub Actions CI.

## Quick start

Requires Python 3.10 or newer.

```bash
python -m venv .venv
source .venv/bin/activate  # Windows: .venv\\Scripts\\activate
python -m pip install -e ".[dev]"
python -m pytest -v
python main.py
```

Run against a FASTA file:

```bash
python main.py --fasta data/demo_sequences.fasta
```

Generate the architecture illustration (requires Matplotlib):

```bash
python docs/generate_diagram.py
```

## Docker

```bash
docker build -t helix-daq:latest .
docker run --rm helix-daq:latest
```

The image build installs the development dependencies and runs the test suite.

## Repository layout

```text
.
├── data/                   # Synthetic demonstration FASTA records
├── docs/                   # Scientific notes, Devpost draft, diagram
├── src/                    # Sequence, FASTA, metrics and parity modules
├── tests/                  # Automated tests
├── .github/workflows/      # CI test workflow
├── main.py                 # CLI demonstration
├── Dockerfile
├── pyproject.toml
└── LICENSE                 # GNU GPL v3
```

## Scientific references

1. SantaLucia, J. Jr. (1998). “A unified view of polymer, dumbbell, and oligonucleotide DNA nearest-neighbor thermodynamics.” *PNAS*, 95(4), 1460–1465. https://doi.org/10.1073/pnas.95.4.1460
2. Shannon, C. E. (1948). “A Mathematical Theory of Communication.” *Bell System Technical Journal*, 27(3), 379–423.
3. Bird, A. (2002). “DNA methylation patterns and epigenetic memory.” *Genes & Development*, 16(1), 6–21. https://doi.org/10.1101/gad.947102

## AI disclosure

Generative AI assistance was used to help draft and implement portions of the repository, including code structure, tests, and documentation. The implementation and scientific assumptions should be independently reviewed before any use beyond educational demonstration.

## Licence

Licensed under the **GNU General Public License v3.0 only**. See [LICENSE](LICENSE).
