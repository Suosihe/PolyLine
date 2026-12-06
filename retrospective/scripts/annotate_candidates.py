#!/usr/bin/env python3
"""Reproduce the recorded review labels for Hi-C-supported candidate positions."""

import argparse
import csv
from collections import Counter
from pathlib import Path

CATEGORY_ORDER = {
    "A_collapsed_region": 0,
    "B_misjoin_candidate": 1,
    "C_weak_collapse": 2,
    "C_high_depth_bp": 2,
    "C_low_coverage_bp": 3,
    "D_het_false_collapse": 4,
    "no_depth_info": 5,
}


def categorize(kind: str, depth: float | None, het: float | None) -> str:
    if depth is None:
        return "no_depth_info"
    if kind == "collapse":
        if depth >= 1.6:
            return "A_collapsed_region"
        if depth < 1.4 and het is not None and het > 0.05:
            return "D_het_false_collapse"
        return "C_weak_collapse"
    if depth < 0.5:
        return "C_low_coverage_bp"
    if depth <= 1.6:
        return "B_misjoin_candidate"
    return "C_high_depth_bp"


def write_candidates(ranked: Path, signals: Path, output: Path, bin_size: int) -> int:
    with signals.open(newline="") as handle:
        windows = {
            (row["contig"], int(row["bin_start"])): (float(row["depth_ratio"]), float(row["het"]))
            for row in csv.DictReader(handle, delimiter="\t")
        }
    hits = []
    with ranked.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["hic_confirmed"] != "1":
                continue
            pos = int(row["breakpoint"])
            start = pos // bin_size * bin_size
            depth, het = windows.get((row["contig"], start), (None, None))
            hits.append(
                (
                    row["contig"],
                    pos,
                    row["type"],
                    float(row["fused_score"]),
                    f"{depth:.2f}" if depth is not None else "NA",
                    f"{het:.3f}" if het is not None else "NA",
                    categorize(row["type"], depth, het),
                )
            )
    hits.sort(key=lambda row: (CATEGORY_ORDER[row[6]], -row[3]))
    with output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(("contig", "breakpoint", "type", "fused_score", "depth_ratio", "het", "category"))
        writer.writerows(hits)
    for category, count in sorted(Counter(row[6] for row in hits).items()):
        print(f"{category}\t{count}")
    return len(hits)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ranked", type=Path, required=True)
    parser.add_argument("--signals", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bin", type=int, default=50_000)
    args = parser.parse_args()
    if args.bin <= 0:
        parser.error("--bin must be positive")
    write_candidates(args.ranked, args.signals, args.output, args.bin)


if __name__ == "__main__":
    main()
