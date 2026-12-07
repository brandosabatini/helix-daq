# HelixDAQ — Devpost submission draft

## Project name
HelixDAQ: Thermodynamic & Epigenetic Genomic Stream Engine

## Elevator pitch
A DAQ-inspired educational genomics pipeline that checks DNA strand integrity and explores entropy, stacking-energy terms, CpG density, methylation heuristics, and parity encoding.

## Inspiration
High-energy physics experiments use staged data-acquisition triggers to screen large information streams. HelixDAQ explores that software architecture as an analogy for a small computational-genomics workflow, connecting sequence checks, information theory, thermodynamic reference values, and epigenetic concepts.

## What it does
- **Level-1 checks:** validates A/C/G/T sequence input, checks template length and complementarity, and demonstrates template-guided mismatch correction.
- **High-level metrics:** computes base-frequency Shannon entropy, a sum of DNA nearest-neighbour stacking terms, and a project-defined CpG-density/methylation heuristic.
- **Parity archive:** encodes bases in two bits and appends a parity bit to each block. This detects some bit errors; it is not a general error-correcting code.
- **CLI and reproducibility:** reads FASTA input, emits JSON reports, includes automated tests, a Dockerfile, and a CI workflow.

## How it was built
The prototype uses Python's standard library for the pipeline, pytest for tests, and Matplotlib for the architecture illustration. The application is split into sequence validation, thermodynamic/epigenetic metrics, template checks and parity encoding, FASTA input, and a command-line runner.

## Limitations
The bundled sequences are synthetic teaching examples, not reference BRCA1 or TP53 sequences and not patient data. The methylation threshold is an illustrative project heuristic. The stacking-energy output sums nearest-neighbour terms but is not a complete duplex free-energy calculation. The repair routine trusts the supplied template and is not a biochemical simulation. The project does not classify variants, diagnose disease, or provide clinical guidance.

## AI disclosure
Generative AI assistance was used to help draft and implement portions of the repository, including code structure, tests, and documentation. The repository should be independently reviewed and scientifically validated before its outputs are used beyond educational demonstration.
