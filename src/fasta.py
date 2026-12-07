"""Small dependency-free FASTA reader for demonstration files."""

from __future__ import annotations

from pathlib import Path


def load_fasta(path: str | Path) -> dict[str, str]:
    """Read FASTA records, rejecting malformed or duplicate identifiers."""
    records: dict[str, list[str]] = {}
    current_id: str | None = None
    with Path(path).open(encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line or line.startswith(";"):
                continue
            if line.startswith(">"):
                identifier = line[1:].split(maxsplit=1)[0] if line[1:].strip() else ""
                if not identifier:
                    raise ValueError(f"Empty FASTA identifier at line {line_number}")
                if identifier in records:
                    raise ValueError(f"Duplicate FASTA identifier {identifier!r}")
                records[identifier] = []
                current_id = identifier
            else:
                if current_id is None:
                    raise ValueError(f"Sequence data before first FASTA header at line {line_number}")
                records[current_id].append("".join(line.split()).upper())
    if not records:
        raise ValueError("No FASTA records found")
    return {identifier: "".join(parts) for identifier, parts in records.items()}
