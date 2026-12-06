#!/usr/bin/env python3
"""Compute assembly-window read depth from minimap2 PAF alignments."""

from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path


def read_sequence_lengths(path: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 2:
                raise ValueError(f"{path}:{line_number}: expected at least two columns")
            lengths[fields[0]] = int(fields[1])
    if not lengths:
        raise ValueError(f"No sequence lengths found in {path}")
    return lengths


def build_windows(lengths: dict[str, int], window_size: int) -> dict[str, list[tuple[int, int]]]:
    windows: dict[str, list[tuple[int, int]]] = {}
    for contig, length in lengths.items():
        windows[contig] = [(start, min(start + window_size, length)) for start in range(0, length, window_size)]
    return windows


def paf_is_primary(fields: list[str]) -> bool:
    for field in fields[12:]:
        if field.startswith("tp:A:"):
            return field == "tp:A:P"
    return True


def add_interval_coverage(
    coverage: dict[tuple[str, int, int], float],
    windows: dict[str, list[tuple[int, int]]],
    contig: str,
    start: int,
    end: int,
    min_alignment_length: int,
) -> None:
    if contig not in windows:
        return
    if end <= start or end - start < min_alignment_length:
        return
    contig_windows = windows[contig]
    window_size = contig_windows[0][1] - contig_windows[0][0] if contig_windows else 0
    if window_size <= 0:
        return
    first_index = max(0, start // window_size)
    last_index = min(len(contig_windows) - 1, (end - 1) // window_size)
    for index in range(first_index, last_index + 1):
        window_start, window_end = contig_windows[index]
        overlap = max(0, min(end, window_end) - max(start, window_start))
        if overlap:
            coverage[(contig, window_start, window_end)] += overlap


def iter_paf_lines(path: Path | None):
    if path is None or str(path) == "-":
        yield from sys.stdin
    else:
        with path.open(encoding="utf-8") as handle:
            yield from handle


def compute_window_depth(
    paf_path: Path | None,
    sequence_lengths: Path,
    output_path: Path,
    window_size: int = 1_000_000,
    min_alignment_length: int = 0,
    primary_only: bool = True,
) -> list[dict[str, str]]:
    lengths = read_sequence_lengths(sequence_lengths)
    windows = build_windows(lengths, window_size)
    coverage: dict[tuple[str, int, int], float] = defaultdict(float)

    for line_number, line in enumerate(iter_paf_lines(paf_path), start=1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) < 12:
            raise ValueError(f"PAF line {line_number}: expected at least 12 columns")
        if primary_only and not paf_is_primary(fields):
            continue
        contig = fields[5]
        target_start = int(fields[7])
        target_end = int(fields[8])
        add_interval_coverage(
            coverage,
            windows,
            contig,
            min(target_start, target_end),
            max(target_start, target_end),
            min_alignment_length,
        )

    rows: list[dict[str, str]] = []
    for contig, contig_windows in windows.items():
        for start, end in contig_windows:
            aligned_bases = coverage.get((contig, start, end), 0.0)
            depth = aligned_bases / (end - start) if end > start else 0.0
            rows.append(
                {
                    "contig": contig,
                    "start": str(start),
                    "end": str(end),
                    "depth": f"{depth:.6f}",
                    "aligned_bases": f"{aligned_bases:.0f}",
                }
            )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["contig", "start", "end", "depth", "aligned_bases"], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return rows


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paf", type=Path, default=None, help="minimap2 PAF file, or stdin when omitted")
    parser.add_argument("--sequence-lengths", required=True, type=Path, help="FASTA .fai or two-column length table")
    parser.add_argument("--output", required=True, type=Path, help="Output window depth TSV")
    parser.add_argument("--window-size", type=int, default=1_000_000)
    parser.add_argument("--min-alignment-length", type=int, default=0)
    parser.add_argument("--include-secondary", action="store_true", help="Include secondary/supplementary PAF hits")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    rows = compute_window_depth(
        paf_path=args.paf,
        sequence_lengths=args.sequence_lengths,
        output_path=args.output,
        window_size=args.window_size,
        min_alignment_length=args.min_alignment_length,
        primary_only=not args.include_secondary,
    )
    print(f"Wrote {len(rows)} window depth rows to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
