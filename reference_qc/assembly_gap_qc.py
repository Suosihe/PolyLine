#!/usr/bin/env python3
"""Audit every run of N/n in an assembly FASTA and within candidate intervals."""

import argparse
import csv
import hashlib
import json
import re
from pathlib import Path


def read_index(path):
    lengths = {}
    for row in path.read_text().splitlines():
        name, length, *_ = row.split("\t")
        if name in lengths:
            raise ValueError("Duplicate FASTA index record: " + name)
        lengths[name] = int(length)
    return lengths


def read_intervals(path, lengths):
    intervals = {}
    for row in path.read_text().splitlines():
        if not row.strip() or row.startswith("#"):
            continue
        name, start, end = row.split()[:3]
        start, end = int(start), int(end)
        if name in intervals or name not in lengths or not 0 <= start < end <= lengths[name]:
            raise ValueError("Duplicate or invalid interval: " + row)
        intervals[name] = (start, end)
    if intervals.keys() != lengths.keys():
        raise ValueError("Expected one candidate interval per sequence")
    return intervals


def n50(lengths):
    total = sum(lengths)
    running = 0
    for length in sorted(lengths, reverse=True):
        running += length
        if running * 2 >= total:
            return length
    raise ValueError("No sequence lengths")


def write_rows(path, header, rows):
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", newline="") as handle:
        table = csv.writer(handle, delimiter="\t", lineterminator="\n")
        table.writerow(header)
        table.writerows(rows)
    tmp.replace(path)


def scan(fasta, index):
    hash_fasta = hashlib.sha256()
    found = {}
    intervals_by_chrom = {}
    gap_pattern = re.compile(b"[Nn]+")
    name = None
    position = 0
    if fasta.suffix == ".gz":
        raise ValueError("Use the uncompressed FASTA corresponding to the supplied index.")
    with fasta.open("rb", buffering=1024 * 1024) as handle:
        for raw in handle:
            hash_fasta.update(raw)
            if raw.startswith(b">"):
                if name is not None:
                    found[name] = position
                name = raw[1:].split()[0].decode("utf-8")
                if name in intervals_by_chrom:
                    raise ValueError("Duplicate FASTA name: " + name)
                gaps = []
                intervals_by_chrom[name] = gaps
                position = 0
                continue
            seq = raw.rstrip(b"\r\n")
            if not seq:
                continue
            if name is None:
                raise ValueError("Sequence occurred before any FASTA header")
            if b"N" in seq or b"n" in seq:
                for match in gap_pattern.finditer(seq):
                    start, end = position + match.start(), position + match.end()
                    if gaps and gaps[-1][1] == start:
                        gaps[-1] = (gaps[-1][0], end)
                    else:
                        gaps.append((start, end))
            position += len(seq)
    if name is not None:
        found[name] = position
    if found != index:
        fail = {name: (index.get(name), found.get(name)) for name in index.keys() | found.keys()
                if index.get(name) != found.get(name)}
        raise ValueError("FASTA/index mismatch: " + str(fail))
    return found, intervals_by_chrom, hash_fasta.hexdigest()


def overlap(a, b, x, y):
    return max(0, min(b, y) - max(a, x))


def summarize(lengths, gaps, candidates):
    per_chromosome = []
    per_run = []
    contig_lengths = []
    for name, length in lengths.items():
        left, right = candidates[name]
        in_candidate = [overlap(a, b, left, right) for a, b in gaps[name]]
        n_bases = sum(b - a for a, b in gaps[name])
        per_chromosome.append(
            (name, length, len(gaps[name]), n_bases, left, right, sum(z > 0 for z in in_candidate),
             sum(in_candidate), n_bases - sum(in_candidate))
        )
        prev_end = 0
        for (start, end), n_in in zip(gaps[name], in_candidate):
            per_run.append((name, start, end, end - start, n_in))
            if start > prev_end:
                contig_lengths.append(start - prev_end)
            prev_end = end
        if prev_end < length:
            contig_lengths.append(length - prev_end)
    return per_chromosome, per_run, contig_lengths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fasta", type=Path)
    parser.add_argument("fai", type=Path)
    parser.add_argument("candidate_bed", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    reference_files = (args.fasta, args.fai, args.candidate_bed)
    before = [(p.stat().st_size, p.stat().st_mtime_ns) for p in reference_files]
    index = read_index(args.fai)
    candidates = read_intervals(args.candidate_bed, index)
    lengths, intervals, checksum = scan(args.fasta, index)
    chromosomes, runs, contigs = summarize(lengths, intervals, candidates)
    after = [(p.stat().st_size, p.stat().st_mtime_ns) for p in reference_files]
    if before != after:
        raise ValueError("An input changed during scanning")
    ref_len = sum(lengths.values())
    total_n = sum(c[3] for c in chromosomes)
    if sum(contigs) + total_n != ref_len:
        raise ValueError("N-free spans plus N-bases do not add to the expected total")
    args.output_dir.mkdir(exist_ok=True, parents=True)
    write_rows(
        args.output_dir / "chromosome_n_qc.tsv",
        ("chromosome", "assembly_bp", "N_runs", "N_bp", "candidate_start0", "candidate_end0",
         "N_runs_overlapping_candidate", "N_bp_inside_candidate", "N_bp_outside_candidate"),
        chromosomes,
    )
    write_rows(
        args.output_dir / "n_runs.tsv",
        ("chromosome", "start0", "end0", "N_bp", "N_bp_inside_candidate"),
        runs,
    )
    result = {
        "fasta": str(args.fasta),
        "fasta_sha256": checksum,
        "fai": str(args.fai),
        "fai_sha256": hashlib.sha256(args.fai.read_bytes()).hexdigest(),
        "candidate_bed": str(args.candidate_bed),
        "candidate_bed_sha256": hashlib.sha256(args.candidate_bed.read_bytes()).hexdigest(),
        "pseudomolecules": len(lengths),
        "assembly_bp": ref_len,
        "pseudomolecule_n50_bp": n50(lengths.values()),
        "N_runs": len(runs),
        "N_bp": total_n,
        "pseudomolecules_with_N": sum(r[2] > 0 for r in chromosomes),
        "candidate_interval_bp": sum(b - a for a, b in candidates.values()),
        "N_runs_overlapping_candidate": sum(r[6] for r in chromosomes),
        "N_bp_inside_candidate": sum(r[7] for r in chromosomes),
        "N_bp_outside_candidate": sum(r[8] for r in chromosomes),
        "N_delimited_span_count": len(contigs),
        "N_delimited_span_n50_bp": n50(contigs),
        "coordinate_convention": "BED zero-based half-open",
    }
    payload = json.dumps(result, indent=2) + "\n"
    path = args.output_dir / "assembly_n_qc.json"
    temp = path.with_suffix(".json.tmp")
    temp.write_text(payload)
    temp.replace(path)
    print(payload, end="")


if __name__ == "__main__":
    main()
