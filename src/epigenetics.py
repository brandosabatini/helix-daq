"""Sequence-level information, stacking-term and illustrative epigenetic metrics."""

from __future__ import annotations

import math
from collections import Counter
from typing import Dict

# Unified DNA nearest-neighbour ΔG°37 stacking terms, kcal/mol (SantaLucia, 1998).
# The output is a sum of stacking terms only; initiation and symmetry terms are omitted.
STACKING_ENERGY = {
    "AA": -1.00, "TT": -1.00, "AT": -0.88, "TA": -0.58,
    "CA": -1.45, "TG": -1.45, "GT": -1.44, "AC": -1.44,
    "CT": -1.28, "AG": -1.28, "GA": -1.30, "TC": -1.30,
    "CG": -2.17, "GC": -2.24, "GG": -1.84, "CC": -1.84,
}

CODON_TABLE = {
    "UUU": "F", "UUC": "F", "UUA": "L", "UUG": "L", "UCU": "S", "UCC": "S",
    "UCA": "S", "UCG": "S", "UAU": "Y", "UAC": "Y", "UAA": "STOP", "UAG": "STOP",
    "UGU": "C", "UGC": "C", "UGA": "STOP", "UGG": "W", "CUU": "L", "CUC": "L",
    "CUA": "L", "CUG": "L", "CCU": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAU": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "CGU": "R", "CGC": "R",
    "CGA": "R", "CGG": "R", "AUU": "I", "AUC": "I", "AUA": "I", "AUG": "M",
    "ACU": "T", "ACC": "T", "ACA": "T", "ACG": "T", "AAU": "N", "AAC": "N",
    "AAA": "K", "AAG": "K", "AGU": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GUU": "V", "GUC": "V", "GUA": "V", "GUG": "V", "GCU": "A", "GCC": "A",
    "GCA": "A", "GCG": "A", "GAU": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGU": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def calculate_shannon_entropy(sequence: str) -> float:
    """Calculate empirical Shannon entropy of symbols in the sequence (bits/base)."""
    sequence = "".join(sequence.split()).upper()
    if not sequence:
        return 0.0
    counts = Counter(sequence)
    length = len(sequence)
    return -sum((count / length) * math.log2(count / length) for count in counts.values())


def calculate_gibbs_stability(sequence: str) -> float:
    """Return sum of tabulated nearest-neighbour stacking terms (kcal/mol)."""
    sequence = "".join(sequence.split()).upper()
    invalid = sorted(set(sequence) - set("ACGT"))
    if invalid:
        raise ValueError(f"Unsupported DNA symbols: {invalid}")
    return round(sum(STACKING_ENERGY[sequence[index:index + 2]] for index in range(len(sequence) - 1)), 3)


def evaluate_chromatin_state(sequence: str, methylation_ratio: float) -> Dict[str, object]:
    """Apply a project-defined CpG/methylation heuristic; not a biological predictor."""
    sequence = "".join(sequence.split()).upper()
    if set(sequence) - set("ACGT"):
        raise ValueError("Sequence must contain only A, C, G and T")
    if not 0.0 <= methylation_ratio <= 1.0:
        raise ValueError("methylation_ratio must be between 0.0 and 1.0")
    cpg_count = sequence.count("CG")
    cpg_density = cpg_count / max(len(sequence), 1)
    # Use non-overlapping CpG sites to avoid counting the shared C/G base
    # repeatedly in synthetic CpG tandem-repeat examples.
    cpg_sites = sequence.count("CG")
    cpg_fraction = cpg_sites / max(len(sequence) / 2, 1)
    index = round(cpg_fraction * methylation_ratio, 4)
    silenced = index > 0.25
    return {
        "cpg_count": cpg_count,
        "cpg_density": round(cpg_density, 4),
        "methylation_ratio": methylation_ratio,
        "silencing_index": index,
        "chromatin_state": "Heterochromatin (Silenced)" if silenced else "Euchromatin (Transcriptionally Active)",
        "relative_transcription_rate": max(0.0, round(1.0 - index * 2.5, 3)),
        "model_note": "Illustrative project heuristic; not calibrated or clinically meaningful.",
    }


def transcribe_and_translate(dna_sequence: str, silenced: bool = False) -> tuple[str, str]:
    """Transcribe a coding-strand DNA fragment and translate frame zero to a stop codon."""
    dna_sequence = "".join(dna_sequence.split()).upper()
    if set(dna_sequence) - set("ACGT"):
        raise ValueError("DNA sequence must contain only A, C, G and T")
    if silenced:
        return "", "[SILENCED_BY_METHYLATION_HEURISTIC]"
    mrna = dna_sequence.replace("T", "U")
    amino_acids = []
    for index in range(0, len(mrna) - 2, 3):
        amino_acid = CODON_TABLE[mrna[index:index + 3]]
        if amino_acid == "STOP":
            break
        amino_acids.append(amino_acid)
    return mrna, "-".join(amino_acids)
