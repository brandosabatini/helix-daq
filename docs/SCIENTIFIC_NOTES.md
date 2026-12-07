# Scientific notes and implementation boundaries

## Nearest-neighbour stacking terms

The `STACKING_ENERGY` table uses the unified DNA nearest-neighbour ΔG°37 values tabulated by SantaLucia (1998), in kcal/mol. The code maps each oriented dinucleotide to its corresponding Watson–Crick nearest-neighbour term.

The implementation currently returns only the sum of those stacking terms. SantaLucia's full duplex ΔG°37 expression also includes initiation terms (including terminal base-pair terms) and, where applicable, a symmetry correction. Therefore, the value emitted by HelixDAQ is intentionally named `gibbs_stacking_sum_kcal_mol`; it is not presented as a complete duplex free-energy estimate.

Reference: SantaLucia, J. Jr. (1998). *A unified view of polymer, dumbbell, and oligonucleotide DNA nearest-neighbor thermodynamics*. PNAS 95(4), 1460–1465. https://doi.org/10.1073/pnas.95.4.1460

## CpG density and methylation

`evaluate_chromatin_state` applies a project-defined index based on the observed CpG count relative to half the sequence length:

`silencing_index = (CpG_count / max(sequence_length / 2, 1)) × methylation_ratio`

This normalization is intended to keep tandem CpG-repeat examples within a bounded range. The threshold of `0.25` and the derived relative transcription score are demonstration choices. They are not calibrated against experimental data, do not account for promoter context or chromatin marks, and are not a model of real gene regulation. The literature reference in the README introduces DNA methylation and epigenetic memory; it does not validate this project's formula.

Reference: Bird, A. (2002). *DNA methylation patterns and epigenetic memory*. Genes & Development 16(1), 6–21. https://doi.org/10.1101/gad.947102

## Template mismatch and parity

The template repair demonstration treats the supplied aligned 3′→5′ strand as authoritative and replaces any non-complementary primary base. It does not model mismatch-recognition proteins, excision, polymerase activity, or ligation. The XOR parity bit detects only some bit-corruption patterns and cannot locate or generally correct an error.

## Shannon entropy

The entropy function is the empirical base-frequency Shannon entropy over A/C/G/T. It describes the distribution of symbols in the supplied string; it does not capture positional dependencies, motifs, regulatory function, or biological information content in a broader sense.
