"""Template-guided mismatch demonstration and simple parity encoding."""

from __future__ import annotations

from typing import Tuple

BASE_TO_BITS = {"A": "00", "C": "01", "G": "10", "T": "11"}
BITS_TO_BASE = {value: key for key, value in BASE_TO_BITS.items()}
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def encode_with_repair_parity(sequence: str, block_size: int = 4) -> str:
    """Encode DNA bases as 2-bit symbols with one XOR parity bit per block.

    This is an integrity/detection demonstration, not a general error-correcting code.
    """
    if block_size < 1:
        raise ValueError("block_size must be positive")
    sequence = "".join(sequence.split()).upper()
    invalid = sorted(set(sequence) - set(BASE_TO_BITS))
    if invalid:
        raise ValueError(f"Unsupported DNA symbols: {invalid}")
    blocks = []
    for offset in range(0, len(sequence), block_size):
        bits = "".join(BASE_TO_BITS[base] for base in sequence[offset:offset + block_size])
        parity = sum(int(bit) for bit in bits) % 2
        blocks.append(f"{bits}:{parity}")
    return "|".join(blocks)


def verify_and_repair_strand(primary: str, complementary: str) -> Tuple[str, int]:
    """Demonstrate template-guided replacement using the supplied complementary strand.

    The template is assumed authoritative and aligned in 3\N{RIGHTWARDS ARROW}5\N{LEFTWARDS ARROW} orientation.
    This is not a biochemical simulation of mismatch-repair pathways.
    """
    primary = "".join(primary.split()).upper()
    complementary = "".join(complementary.split()).upper()
    if len(primary) != len(complementary):
        raise ValueError("Primary and complementary strands must have equal length")
    invalid = (set(primary) | set(complementary)) - set(COMPLEMENT)
    if invalid:
        raise ValueError(f"Unsupported DNA symbols: {sorted(invalid)}")
    repaired = []
    repairs = 0
    for primary_base, template_base in zip(primary, complementary):
        expected = COMPLEMENT[template_base]
        if primary_base != expected:
            repairs += 1
            repaired.append(expected)
        else:
            repaired.append(primary_base)
    return "".join(repaired), repairs
