#!/usr/bin/env python3
"""Convert hifiasm GFA segment records to FASTA."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


def _wrap_sequence(sequence: str, width: int) -> list[str]:
    return [sequence[i : i + width] for i in range(0, len(sequence), width)]


def convert_gfa_to_fasta(input_gfa: str | Path, output_fasta: str | Path, wrap: int = 80) -> int:
    input_gfa = Path(input_gfa)
    output_fasta = Path(output_fasta)
    if wrap <= 0:
        raise ValueError("wrap must be positive")

    output_fasta.parent.mkdir(parents=True, exist_ok=True)
    segment_count = 0
    with input_gfa.open(encoding="utf-8") as source, output_fasta.open("w", encoding="utf-8") as dest:
        for raw_line in source:
            if not raw_line.startswith("S\t"):
                continue
            fields = raw_line.rstrip("\n").split("\t")
            if len(fields) < 3:
                raise ValueError(f"Malformed segment line in {input_gfa}: {raw_line.rstrip()}")
            name = fields[1]
            sequence = fields[2]
            dest.write(f">{name}\n")
            for chunk in _wrap_sequence(sequence, wrap):
                dest.write(chunk + "\n")
            segment_count += 1

    if segment_count == 0:
        output_fasta.unlink(missing_ok=True)
        raise ValueError(f"No segment records found in {input_gfa}")
    return segment_count


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_gfa")
    parser.add_argument("output_fasta")
    parser.add_argument("--wrap", type=int, default=80)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    convert_gfa_to_fasta(args.input_gfa, args.output_fasta, args.wrap)
    return 0


if __name__ == "__main__":
    sys.exit(main())
