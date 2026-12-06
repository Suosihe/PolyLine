#!/usr/bin/env python3
"""Compute basic assembly statistics from a FASTA file."""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path


METRIC_ORDER = (
    "sequence_count",
    "total_length",
    "largest_sequence",
    "n50",
    "n60",
    "n70",
    "n80",
    "n90",
    "n_count",
    "gap_count",
)


def _sequence_lengths_and_gaps(fasta_path: Path) -> tuple[list[int], int, int]:
    lengths: list[int] = []
    current_length = 0
    n_count = 0
    gap_count = 0

    with fasta_path.open(encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_length:
                    lengths.append(current_length)
                current_length = 0
                continue
            sequence = line.upper()
            current_length += len(sequence)
            n_count += sequence.count("N")
            gap_count += len(re.findall(r"N+", sequence))
    if current_length:
        lengths.append(current_length)

    return lengths, n_count, gap_count


def _nx(lengths: list[int], total_length: int, fraction: float) -> int:
    if not lengths or total_length <= 0:
        return 0
    threshold = total_length * fraction
    cumulative = 0
    for length in sorted(lengths, reverse=True):
        cumulative += length
        if cumulative >= threshold:
            return length
    return 0


def compute_fasta_stats(fasta_path: str | Path) -> dict[str, int]:
    fasta_path = Path(fasta_path)
    lengths, n_count, gap_count = _sequence_lengths_and_gaps(fasta_path)
    total_length = sum(lengths)
    stats = {
        "sequence_count": len(lengths),
        "total_length": total_length,
        "largest_sequence": max(lengths) if lengths else 0,
        "n50": _nx(lengths, total_length, 0.50),
        "n60": _nx(lengths, total_length, 0.60),
        "n70": _nx(lengths, total_length, 0.70),
        "n80": _nx(lengths, total_length, 0.80),
        "n90": _nx(lengths, total_length, 0.90),
        "n_count": n_count,
        "gap_count": gap_count,
    }
    return stats


def write_stats(stats: dict[str, int], output_tsv: str | Path) -> None:
    output_tsv = Path(output_tsv)
    output_tsv.parent.mkdir(parents=True, exist_ok=True)
    with output_tsv.open("w", encoding="utf-8") as handle:
        handle.write("metric\tvalue\n")
        for metric in METRIC_ORDER:
            handle.write(f"{metric}\t{stats[metric]}\n")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fasta")
    parser.add_argument("output_tsv")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    stats = compute_fasta_stats(args.fasta)
    write_stats(stats, args.output_tsv)
    return 0


if __name__ == "__main__":
    sys.exit(main())
