#!/usr/bin/env python3
"""Summarize polyploid/homeolog versus haplotig-redundancy evidence."""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path


def read_sequence_lengths(path: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2:
                lengths[fields[0]] = int(fields[1])
    if not lengths:
        raise ValueError(f"No sequence lengths found in {path}")
    return lengths


def n50(lengths: list[int]) -> int:
    total = sum(lengths)
    half = total / 2
    running = 0
    for length in sorted(lengths, reverse=True):
        running += length
        if running >= half:
            return length
    return 0


def read_busco_anchors(path: Path) -> dict[str, set[str]]:
    busco_to_contigs: dict[str, set[str]] = defaultdict(set)
    with path.open(encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            busco_id = row.get("busco_id") or row.get("# Busco id") or row.get("Busco id")
            contig = row.get("contig") or row.get("Sequence")
            if busco_id and contig:
                busco_to_contigs[busco_id].add(contig)
    return busco_to_contigs


def read_clusters(path: Path | None, lengths: dict[str, int]) -> list[dict[str, object]]:
    if not path:
        return []
    path = Path(path)
    if not path.exists():
        return []
    clusters: list[dict[str, object]] = []
    with path.open(encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            contigs = [contig for contig in row.get("contigs", "").split(",") if contig]
            clusters.append(
                {
                    "cluster_id": row.get("cluster_id", ""),
                    "contigs": contigs,
                    "contig_count": len(contigs),
                    "total_length": sum(lengths.get(contig, 0) for contig in contigs),
                    "edge_count": int(row.get("edge_count") or 0),
                    "total_shared_buscos": int(row.get("total_shared_buscos") or 0),
                    "max_pair_shared_buscos": int(row.get("max_pair_shared_buscos") or 0),
                }
            )
    return clusters


def read_depth_summary(path: Path | None) -> dict[str, float | str]:
    if not path:
        return {"status": "missing"}
    path = Path(path)
    if not path.exists():
        return {"status": "missing"}
    values = []
    with path.open(encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            try:
                depth = float(row.get("depth") or row.get("count") or row.get("coverage") or row.get("mean_depth"))
            except (TypeError, ValueError):
                continue
            if depth > 0:
                values.append(depth)
    if not values:
        return {"status": "empty"}
    values.sort()
    median = values[len(values) // 2] if len(values) % 2 else (values[len(values) // 2 - 1] + values[len(values) // 2]) / 2
    mean = sum(values) / len(values)
    high = sum(1 for value in values if value >= median * 1.5)
    low = sum(1 for value in values if value <= median * 0.5)
    return {
        "status": "present",
        "window_count": len(values),
        "median": median,
        "mean": mean,
        "high_1p5x_window_count": high,
        "low_0p5x_window_count": low,
    }


def write_key_value_tsv(path: Path, rows: list[tuple[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        for key, value in rows:
            writer.writerow([key, value])


def write_cluster_summary(path: Path, graph_type: str, clusters: list[dict[str, object]]) -> None:
    with path.open("a", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        for cluster in clusters:
            writer.writerow(
                [
                    graph_type,
                    cluster["cluster_id"],
                    cluster["contig_count"],
                    cluster["total_length"],
                    cluster["edge_count"],
                    cluster["total_shared_buscos"],
                    cluster["max_pair_shared_buscos"],
                    ",".join(cluster["contigs"]),
                ]
            )


def interpretation(copy_distribution: Counter, hifi_depth: dict[str, object], ont_depth: dict[str, object]) -> str:
    multi_copy_buscos = sum(count for copies, count in copy_distribution.items() if copies >= 3)
    depth_missing = hifi_depth.get("status") != "present" and ont_depth.get("status") != "present"
    if multi_copy_buscos and depth_missing:
        return "multi_copy_busco_signal_present_depth_needed_to_separate_homeolog_vs_haplotype"
    if multi_copy_buscos:
        return "multi_copy_busco_signal_present_compare_depth_modes_and_synteny"
    return "weak_multi_copy_signal"


def run_diagnosis(
    sequence_lengths: Path,
    busco_anchors: Path,
    output_dir: Path,
    full_clusters: Path | None = None,
    refined_clusters: Path | None = None,
    hifi_depth: Path | None = None,
    ont_depth: Path | None = None,
    small_contig_threshold: int = 1_000_000,
) -> dict[str, object]:
    output_dir.mkdir(parents=True, exist_ok=True)
    lengths = read_sequence_lengths(sequence_lengths)
    busco_to_contigs = read_busco_anchors(busco_anchors)
    copy_distribution = Counter(len(contigs) for contigs in busco_to_contigs.values())
    full_cluster_rows = read_clusters(full_clusters, lengths)
    refined_cluster_rows = read_clusters(refined_clusters, lengths)
    hifi_depth_summary = read_depth_summary(hifi_depth)
    ont_depth_summary = read_depth_summary(ont_depth)
    length_values = list(lengths.values())
    small_lengths = [length for length in length_values if length < small_contig_threshold]

    summary = {
        "total_length": sum(length_values),
        "contig_count": len(length_values),
        "largest_contig": max(length_values),
        "n50": n50(length_values),
        "small_contig_count": len(small_lengths),
        "small_contig_total_length": sum(small_lengths),
        "busco_count": len(busco_to_contigs),
        "anchor_count": sum(len(contigs) for contigs in busco_to_contigs.values()),
        "full_cluster_count": len(full_cluster_rows),
        "refined_cluster_count": len(refined_cluster_rows),
        "depth_status": "present"
        if hifi_depth_summary.get("status") == "present" or ont_depth_summary.get("status") == "present"
        else "missing",
    }
    for copies, count in sorted(copy_distribution.items()):
        summary[f"busco_copy_{copies}_count"] = count
    summary["interpretation"] = interpretation(copy_distribution, hifi_depth_summary, ont_depth_summary)

    rows: list[tuple[str, object]] = []
    for key in sorted(summary):
        rows.append((key, summary[key]))
    rows.extend((f"hifi_depth_{key}", value) for key, value in sorted(hifi_depth_summary.items()))
    rows.extend((f"ont_depth_{key}", value) for key, value in sorted(ont_depth_summary.items()))
    write_key_value_tsv(output_dir / "redundancy_diagnosis.tsv", rows)

    cluster_path = output_dir / "cluster_length_summary.tsv"
    with cluster_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "graph_type",
                "cluster_id",
                "contig_count",
                "total_length",
                "edge_count",
                "total_shared_buscos",
                "max_pair_shared_buscos",
                "contigs",
            ]
        )
    write_cluster_summary(cluster_path, "full", full_cluster_rows)
    write_cluster_summary(cluster_path, "refined", refined_cluster_rows)
    (output_dir / "redundancy_diagnosis.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sequence-lengths", required=True, type=Path)
    parser.add_argument("--busco-anchors", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--full-clusters", type=Path)
    parser.add_argument("--refined-clusters", type=Path)
    parser.add_argument("--hifi-depth", type=Path)
    parser.add_argument("--ont-depth", type=Path)
    parser.add_argument("--small-contig-threshold", type=int, default=1_000_000)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    summary = run_diagnosis(
        sequence_lengths=args.sequence_lengths,
        busco_anchors=args.busco_anchors,
        output_dir=args.output_dir,
        full_clusters=args.full_clusters,
        refined_clusters=args.refined_clusters,
        hifi_depth=args.hifi_depth,
        ont_depth=args.ont_depth,
        small_contig_threshold=args.small_contig_threshold,
    )
    print(json.dumps(summary, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
