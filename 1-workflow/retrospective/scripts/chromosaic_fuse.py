#!/usr/bin/env python3
"""ChroMosaic fusion + ranking — turn high-recall noisy channels into a ranked,
calibrated candidate list for manual review (the design's intended use).

Merges breakpoint (clip), collapse (depth/het) and allelic (homeo-SNP) predictions
and assigns each a fused score. Key discriminator from diagnosis: TRUE mis-joins are
ISOLATED (1-2 per region); repeat/SD artifacts CLUSTER. So we penalise local
candidate density:  fused = base_score / (1 + local_density_within_W).

Output: ranked predictions.tsv (contig, breakpoint, type, fused_score) — review top-down.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def load(path):
    rows = []
    if not Path(path).exists():
        return rows
    for r in csv.DictReader(open(path), delimiter="\t"):
        sk = "support" if "support" in r else ("score" if "score" in r else "posterior")
        try:
            base = float(r.get(sk, 0) or 0)
        except ValueError:
            base = 0.0
        rows.append({"contig": r["contig"], "pos": int(r["breakpoint"]),
                     "type": r["type"], "base": base})
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--breakpoints", required=True, type=Path, help="chromosaic_v2 predictions.tsv")
    ap.add_argument("--allelic", type=Path, default=None, help="channel_allelic predictions")
    ap.add_argument("--hic-breakpoints", type=Path, default=None, help="channel_hic_llr breaks (orthogonal confirm)")
    ap.add_argument("--output", required=True, type=Path)
    ap.add_argument("--density-window", type=int, default=300000)
    ap.add_argument("--gate-window", type=int, default=100000,
                    help="drop allelic calls within this distance of a clip breakpoint")
    ap.add_argument("--hic-window", type=int, default=100000)
    ap.add_argument("--hic-weight", type=float, default=3.0,
                    help="score multiplier when a breakpoint is Hi-C confirmed")
    a = ap.parse_args()

    preds = load(a.breakpoints)
    bp_only = [p for p in preds if p["type"] != "collapse"]
    if a.allelic:
        allelic = load(a.allelic)
        # GATE: allelic is the no-clip case. Drop allelic near any clip breakpoint,
        # and keep only the single strongest allelic call per contig.
        kept = {}
        for p in allelic:
            near_clip = any(b["contig"] == p["contig"] and abs(b["pos"] - p["pos"]) <= a.gate_window
                            for b in bp_only)
            if near_clip:
                continue
            cur = kept.get(p["contig"])
            if cur is None or p["base"] > cur["base"]:
                kept[p["contig"]] = p
        preds += list(kept.values())

    # local candidate density per prediction (same contig, within window)
    by_contig = {}
    for i, p in enumerate(preds):
        by_contig.setdefault(p["contig"], []).append(i)
    for c, idxs in by_contig.items():
        pos = sorted((preds[i]["pos"], i) for i in idxs)
        for k, (x, i) in enumerate(pos):
            dens = sum(1 for (y, j) in pos if j != i and abs(y - x) <= a.density_window)
            preds[i]["density"] = dens

    # Hi-C confirmation (orthogonal): unsupervised confidence boost, usable on REAL data
    hic = {}
    if a.hic_breakpoints and Path(a.hic_breakpoints).exists():
        for r in csv.DictReader(open(a.hic_breakpoints), delimiter="\t"):
            hic.setdefault(r["contig"], []).append(int(r["breakpoint"]))
    for p in preds:
        p["hic"] = 1 if any(abs(x - p["pos"]) <= a.hic_window for x in hic.get(p["contig"], [])) else 0

    for p in preds:
        # collapse is region-level; keep base. breakpoints/allelic penalised by density,
        # boosted by Hi-C confirmation (the orthogonal precision lever).
        if p["type"] == "collapse":
            p["fused"] = p["base"] * (1 + a.hic_weight * p["hic"])
        else:
            p["fused"] = p["base"] / (1.0 + p["density"]) * (1 + a.hic_weight * p["hic"])

    preds.sort(key=lambda p: p["fused"], reverse=True)
    with open(a.output, "w", newline="") as h:
        w = csv.writer(h, delimiter="\t")
        w.writerow(["contig", "breakpoint", "type", "fused_score", "base", "local_density", "hic_confirmed"])
        for p in preds:
            w.writerow([p["contig"], p["pos"], p["type"], round(p["fused"], 4),
                        round(p["base"], 3), p.get("density", 0), p.get("hic", 0)])
    n_hic = sum(p.get("hic", 0) for p in preds)
    print(f"[done] {len(preds)} ranked predictions ({n_hic} Hi-C confirmed) -> {a.output}")


if __name__ == "__main__":
    main()
