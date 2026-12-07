"""DNA sequence validation and strand utilities."""

from __future__ import annotations

from dataclasses import dataclass

DNA_BASES = frozenset("ACGT")
COMPLEMENT = str.maketrans("ACGT", "TGCA")


@dataclass(frozen=True)
class SequenceValidation:
    valid: bool
    length: int
    invalid_symbols: tuple[str, ...]


def normalize_dna(sequence: str) -> str:
    """Normalize whitespace and case without silently accepting ambiguity codes."""
    return "".join(sequence.split()).upper()


def validate_dna(sequence: str) -> SequenceValidation:
    cleaned = normalize_dna(sequence)
    invalid = tuple(sorted(set(cleaned) - DNA_BASES))
    return SequenceValidation(valid=bool(cleaned) and not invalid, length=len(cleaned), invalid_symbols=invalid)


def reverse_complement(sequence: str) -> str:
    cleaned = normalize_dna(sequence)
    validation = validate_dna(cleaned)
    if not validation.valid:
        raise ValueError(f"Invalid DNA sequence; unsupported symbols: {validation.invalid_symbols}")
    return cleaned.translate(COMPLEMENT)[::-1]
