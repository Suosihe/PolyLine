#!/usr/bin/env python3
"""Project 0-based contig-boundary coordinates into a specific 3D-DNA layout."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path


def placements(assembly: Path) -> dict[str, list[tuple[int, int, int, int, bool]]]:
    records = {}
    groups = []
    with assembly.open() as handle:
        for line in handle:
            if line.startswith(">"):
                contig, index, length = line[1:].split()
                key = int(index)
                if key <= 0 or int(length) <= 0 or key in records:
                    raise ValueError(f"Invalid fragment definition: {line.rstrip()}")
                records[key] = (contig, int(length))
            elif line.strip():
                groups.append([int(token) for token in line.split()])
    if not records or not groups:
        raise ValueError(f"{assembly} must contain definitions and ordering")

    offsets = defaultdict(list)
    total = 0
    for scaffold, group in enumerate(groups, 1):
        local = 0
        for signed_id in group:
            contig, length = records[abs(signed_id)]
            offsets[contig].append((scaffold, local, total, length, signed_id > 0))
            local += length
            total += length
    return offsets


def project(assembly: Path, candidates: Path, output: Path) -> int:
    offsets = placements(assembly)
    columns = ("layout_scaffold_index", "scaffold_boundary_0based", "layout_boundary_0based", "orientation")
    projected = []
    with candidates.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        if "contig" not in fields or "breakpoint" not in fields or set(fields) & set(columns):
            raise ValueError("Candidate TSV requires contig and breakpoint columns and distinct output columns")
        for row in reader:
            contig = row["contig"]
            pos = int(row["breakpoint"])
            entries = offsets.get(contig, [])
            if len(entries) != 1:
                raise ValueError(f"{contig!r} does not have exactly one literal placement in {assembly}")
            scaffold, local, total, length, forward = entries[0]
            if not 0 <= pos <= length:
                raise ValueError(f"Boundary {pos} outside {contig} (length {length})")
            step = pos if forward else length - pos
            projected.append(
                dict(row, **dict(zip(columns, (scaffold, local + step, total + step, "+" if forward else "-"))))
            )
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=[*fields, *columns], delimiter="\t")
        writer.writeheader()
        writer.writerows(projected)
    return len(projected)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", type=Path, required=True)
    parser.add_argument("--candidates", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(f"Projected {project(args.assembly, args.candidates, args.output)} candidate boundaries.")


if __name__ == "__main__":
    main()
