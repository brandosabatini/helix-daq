#!/usr/bin/env python3
"""HelixDAQ command-line demonstration runner."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from src.daq_trigger import run_genomic_daq_pipeline
from src.dna_repair_ecc import encode_with_repair_parity
from src.fasta import load_fasta
from src.sequence import reverse_complement

ROOT = Path(__file__).resolve().parent
DEFAULT_FASTA = ROOT / "data" / "demo_sequences.fasta"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Run the educational HelixDAQ DNA sequence pipeline.")
    parser.add_argument("--fasta", type=Path, default=DEFAULT_FASTA, help="FASTA file containing synthetic demonstration sequences")
    parser.add_argument("--methylation", type=float, default=0.15, help="Illustrative methylation ratio (0.0-1.0); used for every record")
    return parser


def main() -> int:
    args = build_parser().parse_args()
    if not 0.0 <= args.methylation <= 1.0:
        raise SystemExit("--methylation must be between 0.0 and 1.0")
    records = load_fasta(args.fasta)
    print("HelixDAQ | educational genomic DAQ demonstration | GPL-3.0-only")
    print(f"Input: {args.fasta}")
    for record_id, sequence in records.items():
        template = reverse_complement(sequence)[::-1]
        report = run_genomic_daq_pipeline(
            seq_id=record_id,
            dna_seq=sequence,
            complementary_seq=template,
            methylation_ratio=args.methylation,
        )
        report["parity_encoding_preview"] = encode_with_repair_parity(sequence[:16])
        print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
