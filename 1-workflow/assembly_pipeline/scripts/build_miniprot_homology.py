#!/usr/bin/env python3
"""Build BUSCO-supported homologous contig pairs from miniprot PAF."""

from __future__ import annotations

import argparse
import csv
import json
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path


BUSCO_VARIANT_RE = re.compile(r"_\d+$")


@dataclass(frozen=True)
class Hit:
    busco_id: str
    query_id: str
    query_length: int
    query_start: int
    query_end: int
    strand: str
    contig: str
    target_length: int
    start: int
    end: int
    matches: int
    alignment_length: int
    mapq: int
    score: int
    query_coverage: float
    identity: float

    @property
    def span(self) -> int:
        return max(0, self.end - self.start + 1)


def normalize_busco_id(query_id: str) -> str:
    return BUSCO_VARIANT_RE.sub("", query_id)


def parse_score(fields: list[str], fallback: int) -> int:
    for field in fields[12:]:
        if field.startswith("AS:i:"):
            try:
                return int(field.rsplit(":", 1)[1])
            except ValueError:
                return fallback
    return fallback


def parse_paf(path: Path, min_query_coverage: float, min_identity: float) -> tuple[list[Hit], int, dict[str, int]]:
    hits: list[Hit] = []
    contig_lengths: dict[str, int] = {}
    raw_hits = 0
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 12:
                raise ValueError(f"{path}:{line_number}: expected at least 12 PAF fields")
            raw_hits += 1
            query_id = fields[0]
            query_length = int(fields[1])
            query_start = int(fields[2])
            query_end = int(fields[3])
            strand = fields[4]
            contig = fields[5]
            target_length = int(fields[6])
            target_start = int(fields[7])
            target_end = int(fields[8])
            matches = int(fields[9])
            alignment_length = int(fields[10])
            mapq = int(fields[11])
            contig_lengths[contig] = target_length

            query_coverage = (query_end - query_start) / query_length if query_length else 0.0
            identity = matches / alignment_length if alignment_length else 0.0
            if query_coverage < min_query_coverage or identity < min_identity:
                continue

            start = min(target_start, target_end) + 1
            end = max(target_start, target_end)
            score = parse_score(fields, fallback=matches)
            hits.append(
                Hit(
                    busco_id=normalize_busco_id(query_id),
                    query_id=query_id,
                    query_length=query_length,
                    query_start=query_start,
                    query_end=query_end,
                    strand=strand,
                    contig=contig,
                    target_length=target_length,
                    start=start,
                    end=end,
                    matches=matches,
                    alignment_length=alignment_length,
                    mapq=mapq,
                    score=score,
                    query_coverage=query_coverage,
                    identity=identity,
                )
            )
    return hits, raw_hits, contig_lengths


def read_sequence_lengths(path: Path | None) -> dict[str, int]:
    if path is None:
        return {}
    lengths: dict[str, int] = {}
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                raise ValueError(f"{path}:{line_number}: expected FASTA index or two-column sequence lengths")
            lengths[fields[0]] = int(fields[1])
    return lengths


def overlap_fraction(a: Hit, b: Hit) -> float:
    if a.contig != b.contig:
        return 0.0
    overlap = max(0, min(a.end, b.end) - max(a.start, b.start) + 1)
    shortest = min(a.span, b.span)
    return overlap / shortest if shortest else 0.0


def hit_sort_key(hit: Hit) -> tuple[int, float, float, int, int]:
    return (hit.score, hit.query_coverage, hit.identity, hit.span, -hit.start)


def deduplicate_loci(hits: list[Hit], merge_overlap_fraction: float) -> list[Hit]:
    grouped: dict[tuple[str, str], list[Hit]] = defaultdict(list)
    for hit in hits:
        grouped[(hit.busco_id, hit.contig)].append(hit)

    kept_hits: list[Hit] = []
    for group_hits in grouped.values():
        kept_for_group: list[Hit] = []
        for hit in sorted(group_hits, key=hit_sort_key, reverse=True):
            if any(overlap_fraction(hit, kept) >= merge_overlap_fraction for kept in kept_for_group):
                continue
            kept_for_group.append(hit)
        kept_hits.extend(kept_for_group)
    return sorted(kept_hits, key=lambda hit: (hit.busco_id, hit.contig, hit.start, -hit.score))


def cap_copies_per_busco(hits: list[Hit], max_copies_per_busco: int) -> list[Hit]:
    if max_copies_per_busco <= 0:
        return hits
    grouped: dict[str, list[Hit]] = defaultdict(list)
    for hit in hits:
        grouped[hit.busco_id].append(hit)

    capped: list[Hit] = []
    for busco_hits in grouped.values():
        capped.extend(sorted(busco_hits, key=hit_sort_key, reverse=True)[:max_copies_per_busco])
    return sorted(capped, key=lambda hit: (hit.busco_id, hit.contig, hit.start, -hit.score))


def write_anchors(hits: list[Hit], output_path: Path) -> None:
    copy_counts = {busco_id: len(busco_hits) for busco_id, busco_hits in group_hits_by_busco(hits).items()}
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "busco_id",
                "contig",
                "start",
                "end",
                "strand",
                "score",
                "query_coverage",
                "identity",
                "mapq",
                "query_id",
                "copy_count",
            ]
        )
        for hit in hits:
            writer.writerow(
                [
                    hit.busco_id,
                    hit.contig,
                    hit.start,
                    hit.end,
                    hit.strand,
                    hit.score,
                    f"{hit.query_coverage:.4f}",
                    f"{hit.identity:.4f}",
                    hit.mapq,
                    hit.query_id,
                    copy_counts[hit.busco_id],
                ]
            )


def group_hits_by_busco(hits: list[Hit]) -> dict[str, list[Hit]]:
    grouped: dict[str, list[Hit]] = defaultdict(list)
    for hit in hits:
        grouped[hit.busco_id].append(hit)
    return grouped


def build_pair_support(hits: list[Hit]) -> dict[tuple[str, str], set[str]]:
    pair_support: dict[tuple[str, str], set[str]] = defaultdict(set)
    for busco_id, busco_hits in group_hits_by_busco(hits).items():
        contigs = sorted({hit.contig for hit in busco_hits})
        for i, contig_a in enumerate(contigs):
            for contig_b in contigs[i + 1 :]:
                pair_support[(contig_a, contig_b)].add(busco_id)
    return pair_support


def confidence_label(shared_count: int, cluster_min_shared_buscos: int) -> str:
    if shared_count >= cluster_min_shared_buscos:
        return "high"
    return "medium"


def write_pairs(
    pair_support: dict[tuple[str, str], set[str]],
    output_path: Path,
    min_pair_shared_buscos: int,
    cluster_min_shared_buscos: int,
) -> list[tuple[str, str, int, list[str], str]]:
    rows: list[tuple[str, str, int, list[str], str]] = []
    for (contig_a, contig_b), buscos in pair_support.items():
        shared_buscos = sorted(buscos)
        shared_count = len(shared_buscos)
        if shared_count < min_pair_shared_buscos:
            continue
        rows.append(
            (
                contig_a,
                contig_b,
                shared_count,
                shared_buscos,
                confidence_label(shared_count, cluster_min_shared_buscos),
            )
        )

    rows.sort(key=lambda row: (-row[2], row[0], row[1]))
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["contig_a", "contig_b", "shared_busco_count", "shared_busco_ids", "confidence"])
        for contig_a, contig_b, shared_count, shared_buscos, confidence in rows:
            writer.writerow([contig_a, contig_b, shared_count, ",".join(shared_buscos), confidence])
    return rows


def rank_pair_neighbors(
    pair_rows: list[tuple[str, str, int, list[str], str]]
) -> tuple[dict[str, int], dict[tuple[str, str], int]]:
    adjacent: dict[str, list[tuple[str, int, str]]] = defaultdict(list)
    for contig_a, contig_b, shared_count, *_ in pair_rows:
        adjacent[contig_a].append((contig_b, shared_count, contig_b))
        adjacent[contig_b].append((contig_a, shared_count, contig_a))

    best_support: dict[str, int] = {}
    ranks: dict[tuple[str, str], int] = {}
    for contig, neighbors in adjacent.items():
        ordered = sorted(neighbors, key=lambda item: (-item[1], item[2]))
        if ordered:
            best_support[contig] = ordered[0][1]
        for rank, (neighbor, _shared_count, _sort_name) in enumerate(ordered, start=1):
            ranks[(contig, neighbor)] = rank
    return best_support, ranks


def select_refined_pair_rows(
    pair_rows: list[tuple[str, str, int, list[str], str]],
    cluster_min_shared_buscos: int,
    refined_top_n: int,
    refined_min_best_ratio: float,
) -> list[tuple[str, str, int, list[str], str, int, int, float, float]]:
    if refined_top_n <= 0:
        return []

    best_support, ranks = rank_pair_neighbors(pair_rows)
    refined_rows: list[tuple[str, str, int, list[str], str, int, int, float, float]] = []
    for contig_a, contig_b, shared_count, shared_buscos, confidence in pair_rows:
        if shared_count < cluster_min_shared_buscos:
            continue
        rank_a = ranks[(contig_a, contig_b)]
        rank_b = ranks[(contig_b, contig_a)]
        ratio_a = shared_count / best_support[contig_a] if best_support.get(contig_a) else 0.0
        ratio_b = shared_count / best_support[contig_b] if best_support.get(contig_b) else 0.0
        if rank_a > refined_top_n or rank_b > refined_top_n:
            continue
        if ratio_a < refined_min_best_ratio or ratio_b < refined_min_best_ratio:
            continue
        refined_rows.append((contig_a, contig_b, shared_count, shared_buscos, confidence, rank_a, rank_b, ratio_a, ratio_b))

    refined_rows.sort(key=lambda row: (-row[2], row[0], row[1]))
    return refined_rows


def write_refined_pairs(
    refined_rows: list[tuple[str, str, int, list[str], str, int, int, float, float]],
    output_path: Path,
) -> None:
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "contig_a",
                "contig_b",
                "shared_busco_count",
                "shared_busco_ids",
                "confidence",
                "rank_a",
                "rank_b",
                "best_ratio_a",
                "best_ratio_b",
            ]
        )
        for contig_a, contig_b, shared_count, shared_buscos, confidence, rank_a, rank_b, ratio_a, ratio_b in refined_rows:
            writer.writerow(
                [
                    contig_a,
                    contig_b,
                    shared_count,
                    ",".join(shared_buscos),
                    confidence,
                    rank_a,
                    rank_b,
                    f"{ratio_a:.4f}",
                    f"{ratio_b:.4f}",
                ]
            )


def write_pair_filter_audit(
    pair_rows: list[tuple[str, str, int, list[str], str]],
    refined_pair_rows: list[tuple[str, str, int, list[str], str, int, int, float, float]],
    output_path: Path,
    cluster_min_shared_buscos: int,
    refined_top_n: int,
    refined_min_best_ratio: float,
) -> None:
    best_support, ranks = rank_pair_neighbors(pair_rows)
    refined_keys = {(row[0], row[1]) for row in refined_pair_rows}
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "contig_a",
                "contig_b",
                "shared_busco_count",
                "confidence",
                "rank_a",
                "rank_b",
                "best_ratio_a",
                "best_ratio_b",
                "full_cluster_edge",
                "refined_keep",
                "filter_reason",
            ]
        )
        for contig_a, contig_b, shared_count, _shared_buscos, confidence in pair_rows:
            rank_a = ranks.get((contig_a, contig_b), 0)
            rank_b = ranks.get((contig_b, contig_a), 0)
            ratio_a = shared_count / best_support[contig_a] if best_support.get(contig_a) else 0.0
            ratio_b = shared_count / best_support[contig_b] if best_support.get(contig_b) else 0.0
            full_cluster_edge = shared_count >= cluster_min_shared_buscos
            refined_keep = (contig_a, contig_b) in refined_keys
            if refined_keep:
                filter_reason = "kept"
            elif not full_cluster_edge:
                filter_reason = "below_cluster_min_shared_buscos"
            elif rank_a > refined_top_n or rank_b > refined_top_n:
                filter_reason = "outside_top_n"
            elif ratio_a < refined_min_best_ratio or ratio_b < refined_min_best_ratio:
                filter_reason = "below_best_ratio"
            else:
                filter_reason = "filtered"
            writer.writerow(
                [
                    contig_a,
                    contig_b,
                    shared_count,
                    confidence,
                    rank_a,
                    rank_b,
                    f"{ratio_a:.4f}",
                    f"{ratio_b:.4f}",
                    "yes" if full_cluster_edge else "no",
                    "yes" if refined_keep else "no",
                    filter_reason,
                ]
            )


def write_busco_copy_summary(
    filtered_hits: list[Hit],
    deduplicated_hits: list[Hit],
    retained_hits: list[Hit],
    output_path: Path,
) -> None:
    filtered_by_busco = group_hits_by_busco(filtered_hits)
    dedup_by_busco = group_hits_by_busco(deduplicated_hits)
    retained_by_busco = group_hits_by_busco(retained_hits)
    busco_ids = sorted(set(filtered_by_busco) | set(dedup_by_busco) | set(retained_by_busco))
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "busco_id",
                "filtered_hit_count",
                "deduplicated_locus_count",
                "retained_copy_count",
                "capped",
                "retained_contigs",
                "max_score",
                "mean_query_coverage",
                "mean_identity",
            ]
        )
        for busco_id in busco_ids:
            retained = retained_by_busco.get(busco_id, [])
            retained_contigs = sorted({hit.contig for hit in retained})
            max_score = max((hit.score for hit in retained), default=0)
            mean_query_coverage = sum(hit.query_coverage for hit in retained) / len(retained) if retained else 0.0
            mean_identity = sum(hit.identity for hit in retained) / len(retained) if retained else 0.0
            dedup_count = len(dedup_by_busco.get(busco_id, []))
            retained_count = len(retained)
            writer.writerow(
                [
                    busco_id,
                    len(filtered_by_busco.get(busco_id, [])),
                    dedup_count,
                    retained_count,
                    "yes" if dedup_count > retained_count else "no",
                    ",".join(retained_contigs),
                    max_score,
                    f"{mean_query_coverage:.4f}",
                    f"{mean_identity:.4f}",
                ]
            )


def build_cluster_lookup(clusters: list[dict[str, object]]) -> dict[str, str]:
    lookup: dict[str, str] = {}
    for index, cluster in enumerate(clusters, start=1):
        cluster_id = f"HC{index:04d}"
        for contig in cluster["contigs"]:
            lookup[contig] = cluster_id
    return lookup


def build_adjacency_summary(pair_rows: list[tuple[str, str, int, list[str], str]]) -> dict[str, dict[str, object]]:
    adjacent: dict[str, list[tuple[str, int]]] = defaultdict(list)
    for contig_a, contig_b, shared_count, *_ in pair_rows:
        adjacent[contig_a].append((contig_b, shared_count))
        adjacent[contig_b].append((contig_a, shared_count))

    summary: dict[str, dict[str, object]] = {}
    for contig, neighbors in adjacent.items():
        ordered = sorted(neighbors, key=lambda item: (-item[1], item[0]))
        best_partner, best_shared = ordered[0]
        summary[contig] = {
            "degree": len(ordered),
            "best_partner": best_partner,
            "best_shared_buscos": best_shared,
            "neighbor_list": ",".join(f"{partner}:{shared}" for partner, shared in ordered),
        }
    return summary


def write_contig_homology_summary(
    retained_hits: list[Hit],
    contig_lengths: dict[str, int],
    pair_rows: list[tuple[str, str, int, list[str], str]],
    clusters: list[dict[str, object]],
    refined_pair_rows: list[tuple[str, str, int, list[str], str, int, int, float, float]],
    refined_clusters: list[dict[str, object]],
    output_path: Path,
) -> None:
    hits_by_contig: dict[str, list[Hit]] = defaultdict(list)
    for hit in retained_hits:
        hits_by_contig[hit.contig].append(hit)
    all_contigs = sorted(set(contig_lengths) | set(hits_by_contig))
    full_adjacency = build_adjacency_summary(pair_rows)
    refined_basic_rows = [(row[0], row[1], row[2], row[3], row[4]) for row in refined_pair_rows]
    refined_adjacency = build_adjacency_summary(refined_basic_rows)
    full_cluster_lookup = build_cluster_lookup(clusters)
    refined_cluster_lookup = build_cluster_lookup(refined_clusters)

    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "contig",
                "length",
                "anchor_count",
                "unique_busco_count",
                "full_degree",
                "best_full_partner",
                "best_full_shared_buscos",
                "full_cluster_id",
                "refined_degree",
                "best_refined_partner",
                "best_refined_shared_buscos",
                "refined_cluster_id",
                "full_neighbors",
                "refined_neighbors",
            ]
        )
        for contig in all_contigs:
            hits = hits_by_contig.get(contig, [])
            full = full_adjacency.get(contig, {})
            refined = refined_adjacency.get(contig, {})
            writer.writerow(
                [
                    contig,
                    contig_lengths.get(contig, 0),
                    len(hits),
                    len({hit.busco_id for hit in hits}),
                    full.get("degree", 0),
                    full.get("best_partner", ""),
                    full.get("best_shared_buscos", 0),
                    full_cluster_lookup.get(contig, ""),
                    refined.get("degree", 0),
                    refined.get("best_partner", ""),
                    refined.get("best_shared_buscos", 0),
                    refined_cluster_lookup.get(contig, ""),
                    full.get("neighbor_list", ""),
                    refined.get("neighbor_list", ""),
                ]
            )


def write_cluster_diagnostics(
    graph_type: str,
    clusters: list[dict[str, object]],
    contig_lengths: dict[str, int],
    output_path: Path,
    append: bool = False,
) -> None:
    mode = "a" if append else "w"
    with output_path.open(mode, encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        if not append:
            writer.writerow(
                [
                    "graph_type",
                    "cluster_id",
                    "contig_count",
                    "total_length",
                    "edge_count",
                    "edge_density",
                    "total_shared_buscos",
                    "max_pair_shared_buscos",
                    "mean_shared_buscos_per_edge",
                    "contigs",
                ]
            )
        for index, cluster in enumerate(clusters, start=1):
            contigs = cluster["contigs"]
            contig_count = len(contigs)
            edge_count = int(cluster["edge_count"])
            possible_edges = contig_count * (contig_count - 1) / 2
            edge_density = edge_count / possible_edges if possible_edges else 0.0
            total_shared = int(cluster["total_shared_buscos"])
            mean_shared = total_shared / edge_count if edge_count else 0.0
            writer.writerow(
                [
                    graph_type,
                    f"HC{index:04d}",
                    contig_count,
                    sum(contig_lengths.get(contig, 0) for contig in contigs),
                    edge_count,
                    f"{edge_density:.4f}",
                    total_shared,
                    cluster["max_pair_shared_buscos"],
                    f"{mean_shared:.4f}",
                    ",".join(contigs),
                ]
            )


def write_parameters(parameters: dict[str, object], output_path: Path) -> None:
    output_path.write_text(json.dumps(parameters, indent=2, sort_keys=True) + "\n", encoding="utf-8")


class UnionFind:
    def __init__(self) -> None:
        self.parent: dict[str, str] = {}

    def find(self, item: str) -> str:
        if item not in self.parent:
            self.parent[item] = item
        if self.parent[item] != item:
            self.parent[item] = self.find(self.parent[item])
        return self.parent[item]

    def union(self, a: str, b: str) -> None:
        root_a = self.find(a)
        root_b = self.find(b)
        if root_a == root_b:
            return
        if root_b < root_a:
            root_a, root_b = root_b, root_a
        self.parent[root_b] = root_a


def build_clusters(
    pair_rows: list[tuple[str, str, int, list[str], str]],
    cluster_min_shared_buscos: int,
) -> list[dict[str, object]]:
    union_find = UnionFind()
    edge_rows = [row for row in pair_rows if row[2] >= cluster_min_shared_buscos]
    for contig_a, contig_b, *_ in edge_rows:
        union_find.union(contig_a, contig_b)

    components: dict[str, set[str]] = defaultdict(set)
    for contig_a, contig_b, *_ in edge_rows:
        root = union_find.find(contig_a)
        components[root].add(contig_a)
        components[root].add(contig_b)

    clusters: list[dict[str, object]] = []
    for contigs in components.values():
        contig_set = set(contigs)
        cluster_edges = [row for row in edge_rows if row[0] in contig_set and row[1] in contig_set]
        clusters.append(
            {
                "contigs": sorted(contig_set),
                "edge_count": len(cluster_edges),
                "total_shared_buscos": sum(row[2] for row in cluster_edges),
                "max_pair_shared_buscos": max((row[2] for row in cluster_edges), default=0),
            }
        )

    clusters.sort(
        key=lambda cluster: (
            -int(cluster["max_pair_shared_buscos"]),
            -int(cluster["total_shared_buscos"]),
            ",".join(cluster["contigs"]),
        )
    )
    return clusters


def write_clusters(clusters: list[dict[str, object]], output_path: Path) -> None:
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "cluster_id",
                "contig_count",
                "contigs",
                "edge_count",
                "total_shared_buscos",
                "max_pair_shared_buscos",
            ]
        )
        for index, cluster in enumerate(clusters, start=1):
            contigs = cluster["contigs"]
            writer.writerow(
                [
                    f"HC{index:04d}",
                    len(contigs),
                    ",".join(contigs),
                    cluster["edge_count"],
                    cluster["total_shared_buscos"],
                    cluster["max_pair_shared_buscos"],
                ]
            )


def write_summary(summary: dict[str, int], output_path: Path) -> None:
    output_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def build_homology(
    paf_path: Path,
    output_dir: Path,
    sequence_lengths: Path | None = None,
    min_query_coverage: float = 0.7,
    min_identity: float = 0.0,
    merge_overlap_fraction: float = 0.5,
    max_copies_per_busco: int = 8,
    min_pair_shared_buscos: int = 5,
    cluster_min_shared_buscos: int = 20,
    refined_top_n: int = 3,
    refined_min_best_ratio: float = 0.5,
) -> dict[str, int]:
    output_dir.mkdir(parents=True, exist_ok=True)

    filtered_hits, raw_hits, paf_contig_lengths = parse_paf(paf_path, min_query_coverage, min_identity)
    contig_lengths = dict(paf_contig_lengths)
    contig_lengths.update(read_sequence_lengths(sequence_lengths))
    deduplicated_hits = deduplicate_loci(filtered_hits, merge_overlap_fraction)
    high_confidence_hits = cap_copies_per_busco(deduplicated_hits, max_copies_per_busco)
    pair_support = build_pair_support(high_confidence_hits)
    pair_rows = write_pairs(
        pair_support,
        output_dir / "contig_pair_homology.tsv",
        min_pair_shared_buscos,
        cluster_min_shared_buscos,
    )
    clusters = build_clusters(pair_rows, cluster_min_shared_buscos)
    refined_pair_rows = select_refined_pair_rows(
        pair_rows,
        cluster_min_shared_buscos,
        refined_top_n,
        refined_min_best_ratio,
    )
    refined_clusters = build_clusters(refined_pair_rows, cluster_min_shared_buscos)

    write_anchors(high_confidence_hits, output_dir / "high_conf_busco_anchors.tsv")
    write_clusters(clusters, output_dir / "homeolog_contig_clusters.tsv")
    write_refined_pairs(refined_pair_rows, output_dir / "refined_contig_pair_homology.tsv")
    write_clusters(refined_clusters, output_dir / "refined_homeolog_contig_clusters.tsv")
    write_pair_filter_audit(
        pair_rows,
        refined_pair_rows,
        output_dir / "pair_filter_audit.tsv",
        cluster_min_shared_buscos,
        refined_top_n,
        refined_min_best_ratio,
    )
    write_busco_copy_summary(
        filtered_hits,
        deduplicated_hits,
        high_confidence_hits,
        output_dir / "busco_copy_summary.tsv",
    )
    write_contig_homology_summary(
        high_confidence_hits,
        contig_lengths,
        pair_rows,
        clusters,
        refined_pair_rows,
        refined_clusters,
        output_dir / "contig_homology_summary.tsv",
    )
    cluster_diagnostics = output_dir / "cluster_diagnostics.tsv"
    write_cluster_diagnostics("full", clusters, contig_lengths, cluster_diagnostics)
    write_cluster_diagnostics("refined", refined_clusters, contig_lengths, cluster_diagnostics, append=True)

    summary = {
        "raw_hits": raw_hits,
        "filtered_hits": len(filtered_hits),
        "deduplicated_hits": len(deduplicated_hits),
        "high_confidence_hits": len(high_confidence_hits),
        "busco_count": len(group_hits_by_busco(high_confidence_hits)),
        "contig_pair_count": len(pair_rows),
        "cluster_count": len(clusters),
        "refined_pair_count": len(refined_pair_rows),
        "refined_cluster_count": len(refined_clusters),
        "contig_count_with_anchors": len({hit.contig for hit in high_confidence_hits}),
        "contig_count_total": len(contig_lengths),
    }
    write_parameters(
        {
            "paf": str(paf_path),
            "sequence_lengths": str(sequence_lengths) if sequence_lengths else "",
            "min_query_coverage": min_query_coverage,
            "min_identity": min_identity,
            "merge_overlap_fraction": merge_overlap_fraction,
            "max_copies_per_busco": max_copies_per_busco,
            "min_pair_shared_buscos": min_pair_shared_buscos,
            "cluster_min_shared_buscos": cluster_min_shared_buscos,
            "refined_top_n": refined_top_n,
            "refined_min_best_ratio": refined_min_best_ratio,
        },
        output_dir / "parameters.json",
    )
    write_summary(summary, output_dir / "summary.json")
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paf", required=True, type=Path, help="miniprot PAF output against BUSCO proteins")
    parser.add_argument("--output-dir", required=True, type=Path, help="Directory for homology tables")
    parser.add_argument("--sequence-lengths", type=Path, help="Optional FASTA .fai or two-column sequence length table")
    parser.add_argument("--min-query-coverage", type=float, default=0.7)
    parser.add_argument("--min-identity", type=float, default=0.0)
    parser.add_argument("--merge-overlap-fraction", type=float, default=0.5)
    parser.add_argument("--max-copies-per-busco", type=int, default=8)
    parser.add_argument("--min-pair-shared-buscos", type=int, default=5)
    parser.add_argument("--cluster-min-shared-buscos", type=int, default=20)
    parser.add_argument("--refined-top-n", type=int, default=3)
    parser.add_argument("--refined-min-best-ratio", type=float, default=0.5)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    summary = build_homology(
        paf_path=args.paf,
        output_dir=args.output_dir,
        sequence_lengths=args.sequence_lengths,
        min_query_coverage=args.min_query_coverage,
        min_identity=args.min_identity,
        merge_overlap_fraction=args.merge_overlap_fraction,
        max_copies_per_busco=args.max_copies_per_busco,
        min_pair_shared_buscos=args.min_pair_shared_buscos,
        cluster_min_shared_buscos=args.cluster_min_shared_buscos,
        refined_top_n=args.refined_top_n,
        refined_min_best_ratio=args.refined_min_best_ratio,
    )
    print(json.dumps(summary, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
