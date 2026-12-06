#!/usr/bin/env python3
"""Detect homology-constrained Hi-C cluster conflicts in assembly windows."""

from __future__ import annotations

import argparse
import csv
import math
import statistics
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path


CANDIDATE_STATES = {"collapsed_homeolog", "chimera_switch"}


@dataclass
class Window:
    window_id: str
    contig: str
    start: int
    end: int
    ordinal: int
    contig_index: int
    busco_ids: set[str] = field(default_factory=set)
    duplicated_busco_ids: set[str] = field(default_factory=set)
    homolog_windows: set[str] = field(default_factory=set)
    hic_cluster: str = ""
    top_cluster: str = ""
    top_contact: float = 0.0
    second_cluster: str = ""
    second_contact: float = 0.0
    top2_ratio: str = ""
    contact_entropy: float = 0.0
    hifi_depth_count: str = ""
    hifi_depth_ratio: str = ""
    ont_depth_count: str = ""
    ont_depth_ratio: str = ""
    homolog_same_cluster_count: int = 0
    homolog_cluster_count: int = 0
    cluster_switch: bool = False
    state: str = "clean"
    score: int = 0
    reason: str = ""


class UnionFind:
    def __init__(self, items):
        self.parent = {item: item for item in items}
        self.rank = {item: 0 for item in items}

    def find(self, item):
        parent = self.parent[item]
        if parent != item:
            self.parent[item] = self.find(parent)
        return self.parent[item]

    def union(self, left, right):
        left_root = self.find(left)
        right_root = self.find(right)
        if left_root == right_root:
            return
        if self.rank[left_root] < self.rank[right_root]:
            left_root, right_root = right_root, left_root
        self.parent[right_root] = left_root
        if self.rank[left_root] == self.rank[right_root]:
            self.rank[left_root] += 1


def read_sequence_lengths(path):
    lengths = {}
    with Path(path).open(encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 2:
                continue
            try:
                length = int(fields[1])
            except ValueError:
                continue
            lengths[fields[0]] = length
    if not lengths:
        raise ValueError(f"No sequence lengths found in {path}")
    return lengths


def build_windows(lengths, window_size):
    windows = []
    windows_by_contig = {}
    ordinal = 0
    for contig, length in lengths.items():
        contig_windows = []
        for contig_index, start in enumerate(range(0, length, window_size)):
            end = min(start + window_size, length)
            window = Window(
                window_id=f"{contig}:{start}-{end}",
                contig=contig,
                start=start,
                end=end,
                ordinal=ordinal,
                contig_index=contig_index,
            )
            windows.append(window)
            contig_windows.append(window)
            ordinal += 1
        windows_by_contig[contig] = contig_windows
    return windows, windows_by_contig


def window_for_position(windows_by_contig, contig, position):
    contig_windows = windows_by_contig.get(contig)
    if not contig_windows:
        return None
    if position < 0:
        position = 0
    for window in contig_windows:
        if window.start <= position < window.end:
            return window
    return contig_windows[-1]


def _parse_int(value):
    try:
        return int(float(value))
    except ValueError:
        return None


def _parse_float(value):
    try:
        return float(value)
    except ValueError:
        return None


def read_busco_anchors(path, windows_by_contig, window_by_id):
    anchors = []
    busco_to_windows = defaultdict(list)
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(path)
    header = None
    with path.open(encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            fields = line.split("\t")
            if line.startswith("#"):
                continue
            if fields[0].lower() in {"busco_id", "busco id"}:
                header = fields
                continue
            if header:
                row = {name: fields[index] if index < len(fields) else "" for index, name in enumerate(header)}
                busco_id = row.get("busco_id") or row.get("Busco id") or row.get("BUSCO id") or row.get("BUSCO")
                contig = row.get("contig") or row.get("Sequence")
                start = _parse_int(row.get("start", "") or row.get("Gene Start", ""))
                end = _parse_int(row.get("end", "") or row.get("Gene End", ""))
                copy_count = _parse_int(row.get("copy_count", ""))
                status = row.get("status") or row.get("Status")
                if not status:
                    status = "Duplicated" if copy_count and copy_count > 1 else "Complete"
                strand = row.get("strand") or row.get("Strand") or "."
            else:
                if len(fields) < 5:
                    continue
                busco_id, status, contig = fields[0], fields[1], fields[2]
                start = _parse_int(fields[3])
                end = _parse_int(fields[4])
                strand = fields[5] if len(fields) > 5 else "."
            if status.lower() not in {"complete", "duplicated"}:
                continue
            if not busco_id or not contig or start is None or end is None:
                continue
            midpoint = max(0, (min(start, end) + max(start, end)) // 2 - 1)
            window = window_for_position(windows_by_contig, contig, midpoint)
            if window is None:
                continue
            window.busco_ids.add(busco_id)
            busco_to_windows[busco_id].append(window.window_id)
            anchors.append(
                {
                    "busco_id": busco_id,
                    "status": status,
                    "contig": contig,
                    "start": str(start),
                    "end": str(end),
                    "strand": strand,
                    "window_id": window.window_id,
                }
            )

    busco_copy_counts = {busco_id: len(set(ids)) for busco_id, ids in busco_to_windows.items()}
    for busco_id, ids in busco_to_windows.items():
        unique_ids = sorted(set(ids), key=lambda item: window_by_id[item].ordinal)
        if len(unique_ids) < 2:
            continue
        for window_id in unique_ids:
            window_by_id[window_id].duplicated_busco_ids.add(busco_id)
            window_by_id[window_id].homolog_windows.update(other for other in unique_ids if other != window_id)
    for anchor in anchors:
        anchor["copy_count"] = str(busco_copy_counts.get(anchor["busco_id"], 1))
    return anchors


def read_depth_table(path, windows_by_contig, label):
    if not path:
        return {}
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(path)
    counts = defaultdict(float)
    with path.open(encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 4:
                continue
            start = _parse_int(fields[1])
            end = _parse_int(fields[2])
            count = _parse_float(fields[3])
            if start is None or end is None or count is None:
                continue
            midpoint = max(0, (start + end) // 2)
            window = window_for_position(windows_by_contig, fields[0], midpoint)
            if window is None:
                continue
            counts[window.window_id] += count
    nonzero = [value for value in counts.values() if value > 0]
    if not nonzero:
        return {}
    median = statistics.median(nonzero)
    if median <= 0:
        return {}
    return {
        window_id: {
            f"{label}_depth_count": value,
            f"{label}_depth_ratio": value / median,
        }
        for window_id, value in counts.items()
    }


def _parse_contact_fields(fields):
    if not fields:
        return None
    if fields[0].lower() in {"chrom1", "chr1", "contig1"}:
        return "header"
    if len(fields) >= 5 and _parse_int(fields[1]) is not None and _parse_int(fields[3]) is not None:
        count = _parse_int(fields[4])
        return fields[0], _parse_int(fields[1]), fields[2], _parse_int(fields[3]), float(count or 1)
    if len(fields) >= 7 and _parse_int(fields[2]) is not None and _parse_int(fields[6]) is not None:
        return fields[1], _parse_int(fields[2]), fields[5], _parse_int(fields[6]), 1.0
    return None


def read_contacts(path, windows_by_contig, max_contacts=None):
    edges = defaultdict(float)
    records = 0
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(path)
    with path.open(encoding="utf-8") as handle:
        for raw_line in handle:
            if max_contacts is not None and records >= max_contacts:
                break
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            parsed = _parse_contact_fields(line.split())
            if parsed is None:
                continue
            if parsed == "header":
                continue
            chrom1, pos1, chrom2, pos2, count = parsed
            window1 = window_for_position(windows_by_contig, chrom1, pos1)
            window2 = window_for_position(windows_by_contig, chrom2, pos2)
            if window1 is None or window2 is None or window1.window_id == window2.window_id:
                records += 1
                continue
            pair = tuple(sorted((window1.window_id, window2.window_id)))
            edges[pair] += count
            records += 1
    return edges


def cluster_windows(contact_edges, windows, min_contacts=5, top_n_edges_per_window=5):
    window_ids = [window.window_id for window in windows]
    uf = UnionFind(window_ids)
    neighbors = defaultdict(list)
    for (left, right), count in contact_edges.items():
        if count < min_contacts:
            continue
        neighbors[left].append((count, right))
        neighbors[right].append((count, left))
    retained_pairs = set()
    for window_id, items in neighbors.items():
        for count, other in sorted(items, reverse=True)[:top_n_edges_per_window]:
            if count >= min_contacts:
                retained_pairs.add(tuple(sorted((window_id, other))))
    for left, right in retained_pairs:
        uf.union(left, right)

    components = defaultdict(list)
    ordinal_by_id = {window.window_id: window.ordinal for window in windows}
    for window_id in window_ids:
        components[uf.find(window_id)].append(window_id)
    sorted_components = sorted(
        components.values(),
        key=lambda members: min(ordinal_by_id[member] for member in members),
    )
    clusters = {}
    for index, members in enumerate(sorted_components, start=1):
        cluster_id = f"HIC{index:04d}"
        for member in members:
            clusters[member] = cluster_id
    return clusters


def summarize_cluster_contacts(contact_edges, windows, clusters):
    cluster_contacts = {window.window_id: defaultdict(float) for window in windows}
    for (left, right), count in contact_edges.items():
        cluster_contacts[left][clusters.get(right, "")] += count
        cluster_contacts[right][clusters.get(left, "")] += count
    for window in windows:
        items = sorted(cluster_contacts[window.window_id].items(), key=lambda item: item[1], reverse=True)
        if not items:
            continue
        window.top_cluster, window.top_contact = items[0]
        if len(items) > 1:
            window.second_cluster, window.second_contact = items[1]
            if window.second_contact > 0:
                window.top2_ratio = f"{window.top_contact / window.second_contact:.3f}"
        total = sum(value for _, value in items)
        if total > 0:
            entropy = 0.0
            for _, value in items:
                proportion = value / total
                if proportion > 0:
                    entropy -= proportion * math.log2(proportion)
            window.contact_entropy = entropy


def apply_depths(windows, depth_data, label):
    for window in windows:
        values = depth_data.get(window.window_id)
        if not values:
            continue
        count = values[f"{label}_depth_count"]
        ratio = values[f"{label}_depth_ratio"]
        setattr(window, f"{label}_depth_count", f"{count:.3f}")
        setattr(window, f"{label}_depth_ratio", f"{ratio:.3f}")


def _ratio_value(value):
    if value == "":
        return None
    try:
        return float(value)
    except ValueError:
        return None


def assign_states(windows, window_by_id, depth_high_ratio=1.5, ambiguous_top2_ratio=2.0):
    by_contig = defaultdict(list)
    for window in windows:
        by_contig[window.contig].append(window)
    for contig_windows in by_contig.values():
        contig_windows.sort(key=lambda window: window.start)
        previous_cluster = ""
        for window in contig_windows:
            informative_cluster = window.hic_cluster if window.top_contact > 0 else ""
            if previous_cluster and informative_cluster and previous_cluster != informative_cluster:
                window.cluster_switch = True
            if informative_cluster:
                previous_cluster = informative_cluster

    for window in windows:
        homolog_clusters = {
            window_by_id[homolog].hic_cluster
            for homolog in window.homolog_windows
            if window_by_id[homolog].hic_cluster
        }
        window.homolog_cluster_count = len(homolog_clusters)
        window.homolog_same_cluster_count = sum(
            1
            for homolog in window.homolog_windows
            if window_by_id[homolog].hic_cluster and window_by_id[homolog].hic_cluster == window.hic_cluster
        )
        ratios = [
            ratio
            for ratio in (
                _ratio_value(window.hifi_depth_ratio),
                _ratio_value(window.ont_depth_ratio),
            )
            if ratio is not None
        ]
        depth_high = bool(ratios) and max(ratios) >= depth_high_ratio
        top2 = _ratio_value(window.top2_ratio)
        hic_ambiguous = top2 is not None and top2 <= ambiguous_top2_ratio

        if depth_high and (window.homolog_same_cluster_count > 0 or hic_ambiguous):
            window.state = "collapsed_homeolog"
            window.score = 6
            window.reason = "high_depth_and_homology_hic_conflict"
        elif window.cluster_switch:
            window.state = "chimera_switch"
            window.score = 4
            window.reason = "local_hic_cluster_switch"
        elif depth_high:
            window.state = "repeat_like"
            window.score = 2
            window.reason = "high_depth_without_homology_hic_conflict"
        elif not window.hic_cluster or (not window.busco_ids and window.top_contact == 0):
            window.state = "uncertain"
            window.score = 1
            window.reason = "sparse_hic_or_busco_evidence"
        else:
            window.state = "clean"
            window.score = 0
            window.reason = "no_major_conflict"


def merge_candidate_intervals(windows):
    candidates = []
    by_contig = defaultdict(list)
    for window in windows:
        by_contig[window.contig].append(window)
    candidate_index = 1
    for contig, contig_windows in by_contig.items():
        contig_windows.sort(key=lambda window: window.start)
        current = []
        current_state = None
        for window in contig_windows:
            if window.state not in CANDIDATE_STATES:
                if current:
                    candidates.append(_candidate_from_windows(candidate_index, current_state, current))
                    candidate_index += 1
                    current = []
                    current_state = None
                continue
            if current and (window.state != current_state or window.start != current[-1].end):
                candidates.append(_candidate_from_windows(candidate_index, current_state, current))
                candidate_index += 1
                current = []
            current.append(window)
            current_state = window.state
        if current:
            candidates.append(_candidate_from_windows(candidate_index, current_state, current))
            candidate_index += 1
    return candidates


def _candidate_from_windows(candidate_index, state, windows):
    return {
        "candidate_id": f"HCGS_{candidate_index:04d}",
        "contig": windows[0].contig,
        "start": str(windows[0].start),
        "end": str(windows[-1].end),
        "state": state,
        "window_count": str(len(windows)),
        "max_score": str(max(window.score for window in windows)),
        "hic_clusters": ",".join(sorted({window.hic_cluster for window in windows if window.hic_cluster})),
        "busco_support": str(sum(len(window.duplicated_busco_ids) for window in windows)),
        "reason": ";".join(sorted({window.reason for window in windows if window.reason})),
    }


def write_tsv(path, rows, fieldnames):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def read_homology_clusters(path):
    if not path:
        return []
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(path)
    clusters = []
    with path.open(encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            contigs = [contig for contig in row.get("contigs", "").split(",") if contig]
            if not contigs:
                continue
            clusters.append(
                {
                    "cluster_id": row.get("cluster_id", ""),
                    "contigs": contigs,
                    "edge_count": row.get("edge_count", ""),
                    "total_shared_buscos": row.get("total_shared_buscos", ""),
                    "max_pair_shared_buscos": row.get("max_pair_shared_buscos", ""),
                }
            )
    return clusters


def read_homology_contig_summary(path):
    if not path:
        return {}
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(path)
    with path.open(encoding="utf-8") as handle:
        return {row["contig"]: row for row in csv.DictReader(handle, delimiter="\t") if row.get("contig")}


def _format_state_counts(windows):
    counts = defaultdict(int)
    for window in windows:
        counts[window.state] += 1
    return ",".join(f"{state}:{counts[state]}" for state in sorted(counts))


def _max_depth_ratio(windows, label):
    ratios = []
    for window in windows:
        ratio = _ratio_value(getattr(window, f"{label}_depth_ratio"))
        if ratio is not None:
            ratios.append(ratio)
    return max(ratios) if ratios else 0.0


def _mean_depth_ratio(windows, label):
    ratios = []
    for window in windows:
        ratio = _ratio_value(getattr(window, f"{label}_depth_ratio"))
        if ratio is not None:
            ratios.append(ratio)
    return sum(ratios) / len(ratios) if ratios else 0.0


def summarize_homology_clusters(
    homology_clusters,
    homology_contig_summary,
    windows_by_contig,
    window_by_id,
    contact_edges,
    lengths,
    depth_high_ratio,
):
    contig_rows = []
    cluster_rows = []
    candidate_rows = []

    for cluster in homology_clusters:
        cluster_id = cluster["cluster_id"]
        contigs = cluster["contigs"]
        contig_set = set(contigs)
        member_windows = []
        for contig in contigs:
            member_windows.extend(windows_by_contig.get(contig, []))

        hic_label_to_contigs = defaultdict(set)
        chimeric_contigs = []
        high_depth_window_count = 0
        collapse_window_count = 0
        repeat_window_count = 0
        uncertain_window_count = 0
        max_hifi_depth_ratio = 0.0
        max_ont_depth_ratio = 0.0

        for contig in contigs:
            contig_windows = windows_by_contig.get(contig, [])
            hic_clusters = sorted({window.hic_cluster for window in contig_windows if window.hic_cluster})
            switch_count = sum(1 for window in contig_windows if window.cluster_switch)
            if switch_count > 0:
                chimeric_contigs.append(contig)
            for window in contig_windows:
                if window.hic_cluster:
                    hic_label_to_contigs[window.hic_cluster].add(contig)
            contig_hifi_max = _max_depth_ratio(contig_windows, "hifi")
            contig_ont_max = _max_depth_ratio(contig_windows, "ont")
            max_hifi_depth_ratio = max(max_hifi_depth_ratio, contig_hifi_max)
            max_ont_depth_ratio = max(max_ont_depth_ratio, contig_ont_max)
            row = homology_contig_summary.get(contig, {})
            contig_rows.append(
                {
                    "contig": contig,
                    "homology_cluster_id": cluster_id,
                    "length": row.get("length") or lengths.get(contig, 0),
                    "window_count": len(contig_windows),
                    "hic_cluster_count": len(hic_clusters),
                    "hic_clusters": ",".join(hic_clusters),
                    "cluster_switch_window_count": switch_count,
                    "max_hifi_depth_ratio": f"{contig_hifi_max:.3f}",
                    "max_ont_depth_ratio": f"{contig_ont_max:.3f}",
                    "window_state_counts": _format_state_counts(contig_windows),
                    "anchor_count": row.get("anchor_count", ""),
                    "unique_busco_count": row.get("unique_busco_count", ""),
                    "best_refined_partner": row.get("best_refined_partner", ""),
                    "best_refined_shared_buscos": row.get("best_refined_shared_buscos", ""),
                }
            )

        for window in member_windows:
            ratios = [
                ratio
                for ratio in (
                    _ratio_value(window.hifi_depth_ratio),
                    _ratio_value(window.ont_depth_ratio),
                )
                if ratio is not None
            ]
            if ratios and max(ratios) >= depth_high_ratio:
                high_depth_window_count += 1
            if window.state == "collapsed_homeolog":
                collapse_window_count += 1
            elif window.state == "repeat_like":
                repeat_window_count += 1
            elif window.state == "uncertain":
                uncertain_window_count += 1

        internal_contacts = 0.0
        external_contacts = 0.0
        external_by_contig = defaultdict(float)
        for (left, right), count in contact_edges.items():
            left_contig = window_by_id[left].contig
            right_contig = window_by_id[right].contig
            left_in = left_contig in contig_set
            right_in = right_contig in contig_set
            if left_in and right_in and left_contig != right_contig:
                internal_contacts += count
            elif left_in != right_in:
                external_contacts += count
                external_by_contig[right_contig if left_in else left_contig] += count

        top_external_contig = ""
        top_external_contacts = 0.0
        if external_by_contig:
            top_external_contig, top_external_contacts = sorted(
                external_by_contig.items(), key=lambda item: (-item[1], item[0])
            )[0]

        shared_hic_cluster_count = sum(1 for contigs_in_hic in hic_label_to_contigs.values() if len(contigs_in_hic) >= 2)
        chimera_signal_count = len(chimeric_contigs)
        collapse_signal_count = collapse_window_count
        if collapse_signal_count == 0 and high_depth_window_count > 0 and shared_hic_cluster_count > 0:
            collapse_signal_count = shared_hic_cluster_count

        if collapse_signal_count > 0:
            state = "collapsed_homeolog"
            score = 6
            reason = f"collapse_signal={collapse_signal_count};chimera_signal={chimera_signal_count}"
        elif chimera_signal_count > 0:
            state = "chimera_switch"
            score = 4
            reason = f"chimera_signal={chimera_signal_count}"
        elif high_depth_window_count > 0:
            state = "repeat_like"
            score = 2
            reason = f"high_depth_windows={high_depth_window_count}"
        elif not member_windows or (internal_contacts == 0 and external_contacts == 0):
            state = "uncertain"
            score = 1
            reason = "sparse_hic_or_homology_window_evidence"
        else:
            state = "clean"
            score = 0
            reason = "no_major_cluster_conflict"

        cluster_row = {
            "homology_cluster_id": cluster_id,
            "contig_count": len(contigs),
            "contigs": ",".join(contigs),
            "total_length": sum(int(lengths.get(contig, 0)) for contig in contigs),
            "window_count": len(member_windows),
            "hic_cluster_count": len(hic_label_to_contigs),
            "shared_hic_cluster_count": shared_hic_cluster_count,
            "chimeric_contigs": ",".join(chimeric_contigs),
            "high_depth_window_count": high_depth_window_count,
            "collapse_window_count": collapse_window_count,
            "repeat_window_count": repeat_window_count,
            "uncertain_window_count": uncertain_window_count,
            "mean_hifi_depth_ratio": f"{_mean_depth_ratio(member_windows, 'hifi'):.3f}",
            "max_hifi_depth_ratio": f"{max_hifi_depth_ratio:.3f}",
            "mean_ont_depth_ratio": f"{_mean_depth_ratio(member_windows, 'ont'):.3f}",
            "max_ont_depth_ratio": f"{max_ont_depth_ratio:.3f}",
            "internal_hic_contacts": f"{internal_contacts:.3f}",
            "external_hic_contacts": f"{external_contacts:.3f}",
            "top_external_contig": top_external_contig,
            "top_external_contacts": f"{top_external_contacts:.3f}",
            "window_state_counts": _format_state_counts(member_windows),
            "state": state,
            "score": score,
            "reason": reason,
        }
        cluster_rows.append(cluster_row)
        if state != "clean":
            candidate_rows.append(
                {
                    "homology_cluster_id": cluster_id,
                    "state": state,
                    "score": score,
                    "contig_count": len(contigs),
                    "contigs": ",".join(contigs),
                    "reason": reason,
                }
            )

    return cluster_rows, candidate_rows, contig_rows


def run_hcgs(
    sequence_lengths,
    busco_full_table,
    contacts,
    output_dir,
    window_size=1_000_000,
    hifi_depth=None,
    ont_depth=None,
    min_contacts=5,
    top_n_edges_per_window=5,
    depth_high_ratio=1.5,
    ambiguous_top2_ratio=2.0,
    max_contacts=None,
    homology_clusters=None,
    homology_contigs=None,
):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    lengths = read_sequence_lengths(sequence_lengths)
    windows, windows_by_contig = build_windows(lengths, window_size)
    window_by_id = {window.window_id: window for window in windows}

    anchors = read_busco_anchors(busco_full_table, windows_by_contig, window_by_id)
    contact_edges = read_contacts(contacts, windows_by_contig, max_contacts=max_contacts)
    clusters = cluster_windows(contact_edges, windows, min_contacts, top_n_edges_per_window)
    for window in windows:
        window.hic_cluster = clusters.get(window.window_id, "")
    summarize_cluster_contacts(contact_edges, windows, clusters)

    apply_depths(windows, read_depth_table(hifi_depth, windows_by_contig, "hifi"), "hifi")
    apply_depths(windows, read_depth_table(ont_depth, windows_by_contig, "ont"), "ont")
    assign_states(windows, window_by_id, depth_high_ratio, ambiguous_top2_ratio)
    candidates = merge_candidate_intervals(windows)
    homology_cluster_rows = []
    homology_candidate_rows = []
    homology_contig_rows = []
    if homology_clusters:
        homology_cluster_rows, homology_candidate_rows, homology_contig_rows = summarize_homology_clusters(
            read_homology_clusters(homology_clusters),
            read_homology_contig_summary(homology_contigs),
            windows_by_contig,
            window_by_id,
            contact_edges,
            lengths,
            depth_high_ratio,
        )

    write_tsv(
        output_dir / "01_busco_anchors.tsv",
        anchors,
        ["busco_id", "status", "contig", "start", "end", "strand", "window_id", "copy_count"],
    )
    cluster_rows = [
        {
            "window_id": window.window_id,
            "contig": window.contig,
            "start": window.start,
            "end": window.end,
            "hic_cluster": window.hic_cluster,
            "top_cluster": window.top_cluster,
            "top_contact": f"{window.top_contact:.3f}",
            "second_cluster": window.second_cluster,
            "second_contact": f"{window.second_contact:.3f}",
            "top2_ratio": window.top2_ratio,
            "contact_entropy": f"{window.contact_entropy:.3f}",
        }
        for window in windows
    ]
    write_tsv(
        output_dir / "02_hic_clusters.tsv",
        cluster_rows,
        [
            "window_id",
            "contig",
            "start",
            "end",
            "hic_cluster",
            "top_cluster",
            "top_contact",
            "second_cluster",
            "second_contact",
            "top2_ratio",
            "contact_entropy",
        ],
    )
    matrix_rows = [
        {
            "window_id": window.window_id,
            "contig": window.contig,
            "start": window.start,
            "end": window.end,
            "busco_count": len(window.busco_ids),
            "duplicated_busco_count": len(window.duplicated_busco_ids),
            "homolog_window_count": len(window.homolog_windows),
            "homolog_same_cluster_count": window.homolog_same_cluster_count,
            "homolog_cluster_count": window.homolog_cluster_count,
            "hic_cluster": window.hic_cluster,
            "top_cluster": window.top_cluster,
            "top_contact": f"{window.top_contact:.3f}",
            "second_cluster": window.second_cluster,
            "second_contact": f"{window.second_contact:.3f}",
            "top2_ratio": window.top2_ratio,
            "contact_entropy": f"{window.contact_entropy:.3f}",
            "hifi_depth_count": window.hifi_depth_count,
            "hifi_depth_ratio": window.hifi_depth_ratio,
            "ont_depth_count": window.ont_depth_count,
            "ont_depth_ratio": window.ont_depth_ratio,
            "cluster_switch": "1" if window.cluster_switch else "0",
            "state": window.state,
            "score": window.score,
            "reason": window.reason,
        }
        for window in windows
    ]
    matrix_fields = [
        "window_id",
        "contig",
        "start",
        "end",
        "busco_count",
        "duplicated_busco_count",
        "homolog_window_count",
        "homolog_same_cluster_count",
        "homolog_cluster_count",
        "hic_cluster",
        "top_cluster",
        "top_contact",
        "second_cluster",
        "second_contact",
        "top2_ratio",
        "contact_entropy",
        "hifi_depth_count",
        "hifi_depth_ratio",
        "ont_depth_count",
        "ont_depth_ratio",
        "cluster_switch",
        "state",
        "score",
        "reason",
    ]
    write_tsv(output_dir / "03_window_signal_matrix.tsv", matrix_rows, matrix_fields)

    with (output_dir / "04_candidate_intervals.bed").open("w", encoding="utf-8") as handle:
        for candidate in candidates:
            handle.write(
                "\t".join(
                    [
                        candidate["contig"],
                        candidate["start"],
                        candidate["end"],
                        candidate["candidate_id"],
                        candidate["max_score"],
                        candidate["state"],
                    ]
                )
                + "\n"
            )
    write_tsv(
        output_dir / "05_candidate_intervals.report.tsv",
        candidates,
        [
            "candidate_id",
            "contig",
            "start",
            "end",
            "state",
            "window_count",
            "max_score",
            "hic_clusters",
            "busco_support",
            "reason",
        ],
    )
    write_tsv(
        output_dir / "06_homology_cluster_signal_matrix.tsv",
        homology_cluster_rows,
        [
            "homology_cluster_id",
            "contig_count",
            "contigs",
            "total_length",
            "window_count",
            "hic_cluster_count",
            "shared_hic_cluster_count",
            "chimeric_contigs",
            "high_depth_window_count",
            "collapse_window_count",
            "repeat_window_count",
            "uncertain_window_count",
            "mean_hifi_depth_ratio",
            "max_hifi_depth_ratio",
            "mean_ont_depth_ratio",
            "max_ont_depth_ratio",
            "internal_hic_contacts",
            "external_hic_contacts",
            "top_external_contig",
            "top_external_contacts",
            "window_state_counts",
            "state",
            "score",
            "reason",
        ],
    )
    write_tsv(
        output_dir / "07_homology_cluster_candidates.tsv",
        homology_candidate_rows,
        ["homology_cluster_id", "state", "score", "contig_count", "contigs", "reason"],
    )
    write_tsv(
        output_dir / "08_homology_contig_signal_matrix.tsv",
        homology_contig_rows,
        [
            "contig",
            "homology_cluster_id",
            "length",
            "window_count",
            "hic_cluster_count",
            "hic_clusters",
            "cluster_switch_window_count",
            "max_hifi_depth_ratio",
            "max_ont_depth_ratio",
            "window_state_counts",
            "anchor_count",
            "unique_busco_count",
            "best_refined_partner",
            "best_refined_shared_buscos",
        ],
    )
    return {
        "windows": len(windows),
        "busco_anchors": len(anchors),
        "contacts": len(contact_edges),
        "candidates": len(candidates),
        "homology_clusters": len(homology_cluster_rows),
        "homology_cluster_candidates": len(homology_candidate_rows),
    }


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sequence-lengths", required=True, help="FAI or chrom.sizes file")
    parser.add_argument("--busco-full-table", required=True, help="BUSCO full_table.tsv")
    parser.add_argument("--contacts", required=True, help="Juicer merged_nodups.txt or compact contact TSV")
    parser.add_argument("--output-dir", required=True, help="Directory for HCGS outputs")
    parser.add_argument("--window-size", type=int, default=1_000_000)
    parser.add_argument("--hifi-depth", default=None, help="Optional HiFi count/depth TSV")
    parser.add_argument("--ont-depth", default=None, help="Optional ONT count/depth TSV")
    parser.add_argument("--min-contacts", type=int, default=5)
    parser.add_argument("--top-n-edges-per-window", type=int, default=5)
    parser.add_argument("--depth-high-ratio", type=float, default=1.5)
    parser.add_argument("--ambiguous-top2-ratio", type=float, default=2.0)
    parser.add_argument("--max-contacts", type=int, default=None, help="Optional smoke-test cap")
    parser.add_argument("--homology-clusters", default=None, help="Optional refined_homeolog_contig_clusters.tsv")
    parser.add_argument("--homology-contigs", default=None, help="Optional contig_homology_summary.tsv")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    summary = run_hcgs(
        sequence_lengths=args.sequence_lengths,
        busco_full_table=args.busco_full_table,
        contacts=args.contacts,
        output_dir=args.output_dir,
        window_size=args.window_size,
        hifi_depth=args.hifi_depth,
        ont_depth=args.ont_depth,
        min_contacts=args.min_contacts,
        top_n_edges_per_window=args.top_n_edges_per_window,
        depth_high_ratio=args.depth_high_ratio,
        ambiguous_top2_ratio=args.ambiguous_top2_ratio,
        max_contacts=args.max_contacts,
        homology_clusters=args.homology_clusters,
        homology_contigs=args.homology_contigs,
    )
    print(
        "HCGS complete: {windows} windows, {busco_anchors} BUSCO anchors, "
        "{contacts} contact edges, {candidates} candidates, "
        "{homology_clusters} homology clusters".format(**summary)
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
