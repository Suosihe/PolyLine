#!/usr/bin/env python3
"""Convert miniprot PAF alignments against a BUSCO protein DB to BUSCO-like anchors."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path


VARIANT_SUFFIX = re.compile(r"_[0-9]+$")


def normalize_busco_id(query_name):
    return VARIANT_SUFFIX.sub("", query_name.split()[0])


def _score_from_tags(fields):
    for field in fields[12:]:
        if field.startswith("AS:i:"):
            try:
                return int(field.rsplit(":", 1)[1])
            except ValueError:
                return 0
    return 0


def read_paf_hits(paf_path, min_query_coverage=0.35, min_mapq=0):
    hits = []
    with Path(paf_path).open(encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 12:
                continue
            try:
                query_length = int(fields[1])
                query_start = int(fields[2])
                query_end = int(fields[3])
                target_start = int(fields[7])
                target_end = int(fields[8])
                mapq = int(fields[11])
            except ValueError:
                continue
            if query_length <= 0:
                continue
            query_coverage = (query_end - query_start) / query_length
            if query_coverage < min_query_coverage or mapq < min_mapq:
                continue
            start = min(target_start, target_end) + 1
            end = max(target_start, target_end)
            hits.append(
                {
                    "busco_id": normalize_busco_id(fields[0]),
                    "query_id": fields[0],
                    "contig": fields[5],
                    "start": start,
                    "end": end,
                    "strand": fields[4],
                    "query_coverage": query_coverage,
                    "mapq": mapq,
                    "score": _score_from_tags(fields),
                }
            )
    hits.sort(key=lambda row: (row["busco_id"], row["contig"], row["start"], row["end"], row["query_id"]))
    return hits


def convert_paf_to_busco_table(paf_path, output_path, min_query_coverage=0.35, min_mapq=0):
    hits = read_paf_hits(paf_path, min_query_coverage=min_query_coverage, min_mapq=min_mapq)
    copy_counts = {}
    for hit in hits:
        copy_counts.setdefault(hit["busco_id"], set()).add((hit["contig"], hit["start"], hit["end"]))

    rows = []
    for hit in hits:
        status = "Duplicated" if len(copy_counts[hit["busco_id"]]) > 1 else "Complete"
        rows.append(
            {
                "busco_id": hit["busco_id"],
                "status": status,
                "contig": hit["contig"],
                "start": str(hit["start"]),
                "end": str(hit["end"]),
                "strand": hit["strand"],
                "score": str(hit["score"]),
                "query_coverage": f"{hit['query_coverage']:.3f}",
                "mapq": str(hit["mapq"]),
                "query_id": hit["query_id"],
            }
        )

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        handle.write("# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tQuery Coverage\tMapQ\tQuery ID\n")
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        for row in rows:
            writer.writerow(
                [
                    row["busco_id"],
                    row["status"],
                    row["contig"],
                    row["start"],
                    row["end"],
                    row["strand"],
                    row["score"],
                    row["query_coverage"],
                    row["mapq"],
                    row["query_id"],
                ]
            )
    return rows


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paf", required=True, help="miniprot PAF output")
    parser.add_argument("--output", required=True, help="BUSCO-like full_table.tsv output")
    parser.add_argument("--min-query-coverage", type=float, default=0.35)
    parser.add_argument("--min-mapq", type=int, default=0)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    rows = convert_paf_to_busco_table(
        paf_path=args.paf,
        output_path=args.output,
        min_query_coverage=args.min_query_coverage,
        min_mapq=args.min_mapq,
    )
    print(f"Wrote {len(rows)} BUSCO-like anchor rows to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
