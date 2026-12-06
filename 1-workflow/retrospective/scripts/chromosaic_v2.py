#!/usr/bin/env python3
"""ChroMosaic v2 engine — collapse HMM + composition-blind clip change-point.

Fixes the v1 phase-track flaw (couldn't see same-composition junctions: inversions,
near-identical homeologs) and the precision blow-up (coarse clip counting).

Two principled layers:
  1) COLLAPSE: 2-state HMM {clean, collapse} over depth-ratio + het-density with
     forward-backward; a region is collapse where P(collapse) is high for >=K bins.
     (denoises single-bin depth spikes -> controls collapse precision)
  2) BREAKPOINT: fine clip-position clustering. A true junction = many reads soft-clip
     within a NARROW window (sharp peak); repeat clips are diffuse and rejected by the
     support+sharpness threshold. Base-level localization (median clip pos).
     This is composition-blind, so it catches inversions and homeolog chimeras.

Output: predictions.tsv (contig, breakpoint, type, support) + collapse_posteriors.tsv
"""

from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
import pysam

NEG_INF = -1e30


def read_fai(path):
    return {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(path) if l.strip()}


def depth_het(bam, contig, length, binsize, min_dp, het_min):
    cov = bam.count_coverage(contig, 0, length, quality_threshold=0)
    arr = np.vstack([np.asarray(c, dtype=np.float64) for c in cov])
    tot = arr.sum(axis=0)
    mx = arr.max(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        altf = np.where(tot > 0, 1.0 - mx / tot, 0.0)
    het = (tot >= min_dp) & (altf >= het_min)
    nb = (length + binsize - 1) // binsize
    depth = np.zeros(nb); hetd = np.zeros(nb)
    for b in range(nb):
        s, e = b * binsize, min((b + 1) * binsize, length)
        seg = tot[s:e]
        depth[b] = seg.mean() if e > s else 0.0
        cm = seg >= min_dp
        hetd[b] = het[s:e][cm].mean() if cm.any() else 0.0
    return depth, hetd


def clip_positions(bam, contig, min_clip):
    """All soft-clip reference positions on a contig (leading + trailing)."""
    pos = []
    for r in bam.fetch(contig):
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        cig = r.cigartuples
        if not cig:
            continue
        if cig[0][0] == 4 and cig[0][1] >= min_clip:
            pos.append(r.reference_start)
        if cig[-1][0] == 4 and cig[-1][1] >= min_clip:
            pos.append(r.reference_end or r.reference_start)
    return sorted(pos)


def span_count(bam, contig, center, flank):
    """Reads aligned CONTINUOUSLY across [center-flank, center+flank].
    True mis-join: ~0 (no read spans two distinct loci). Repeat edge: ~depth."""
    lo, hi = max(0, center - flank), center + flank
    n = 0
    for r in bam.fetch(contig, lo, hi + 1):
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if r.reference_start <= lo and (r.reference_end or 0) >= hi:
            n += 1
    return n


def lnorm(x, mu, sd):
    return -0.5 * ((x - mu) / sd) ** 2 - np.log(sd * math.sqrt(2 * math.pi))


def _lse(v):
    m = np.max(v)
    return m + math.log(np.sum(np.exp(v - m))) if m > NEG_INF else NEG_INF


def collapse_hmm(dr, hetd, a):
    """2-state forward-backward; returns P(collapse) per bin."""
    T = len(dr)
    if T == 0:
        return np.zeros(0)
    em = np.zeros((T, 2))
    em[:, 0] = lnorm(dr, 1.0, a.sd_depth) + lnorm(hetd, a.het_clean, a.sd_het)
    em[:, 1] = lnorm(dr, a.collapse_depth, a.sd_depth_coll) + lnorm(hetd, a.het_collapse, a.sd_het_coll)
    lt = np.log(np.array([[1 - a.p_enter, a.p_enter], [a.p_exit, 1 - a.p_exit]]))
    pi = np.log(np.array([0.98, 0.02]))
    f = np.full((T, 2), NEG_INF); f[0] = pi + em[0]
    for t in range(1, T):
        for j in range(2):
            f[t, j] = em[t, j] + _lse(f[t-1] + lt[:, j])
    b = np.full((T, 2), NEG_INF); b[T-1] = 0.0
    for t in range(T-2, -1, -1):
        for i in range(2):
            b[t, i] = _lse(lt[i, :] + em[t+1] + b[t+1])
    ll = _lse(f[T-1])
    return np.exp(f + b - ll)[:, 1]


def cluster_breakpoints(positions, a):
    """Sharp clip clusters: >= min_support clips within a window -> breakpoint."""
    if not positions:
        return []
    bps = []
    n = len(positions)
    i = 0
    while i < n:
        j = i
        while j < n and positions[j] - positions[i] <= a.clip_window:
            j += 1
        # window [i, j): try to grow a dense cluster greedily
        support = j - i
        if support >= a.min_support:
            center = int(np.median(positions[i:j]))
            bps.append((center, support))
            i = j
        else:
            i += 1
    # merge bp within merge_dist (keep higher support)
    bps.sort()
    merged = []
    for c, s in bps:
        if merged and c - merged[-1][0] <= a.merge_dist:
            if s > merged[-1][1]:
                merged[-1] = (c, s)
        else:
            merged.append((c, s))
    return merged


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--assembly", required=True, type=Path)
    ap.add_argument("--fai", required=True, type=Path)
    ap.add_argument("--bam", required=True, type=Path)
    ap.add_argument("--output-dir", required=True, type=Path)
    ap.add_argument("--bin", type=int, default=50000)
    ap.add_argument("--min-dp", type=int, default=5)
    ap.add_argument("--het-min", type=float, default=0.2)
    # collapse HMM
    ap.add_argument("--collapse-depth", type=float, default=1.9)
    ap.add_argument("--sd-depth", type=float, default=0.35)
    ap.add_argument("--sd-depth-coll", type=float, default=0.5)
    ap.add_argument("--het-clean", type=float, default=0.01)
    ap.add_argument("--het-collapse", type=float, default=0.10)
    ap.add_argument("--sd-het", type=float, default=0.03)
    ap.add_argument("--sd-het-coll", type=float, default=0.06)
    ap.add_argument("--p-enter", type=float, default=1e-3)
    ap.add_argument("--p-exit", type=float, default=0.05)
    ap.add_argument("--collapse-post", type=float, default=0.5)
    ap.add_argument("--min-collapse-bins", type=int, default=3)
    # clip breakpoints
    ap.add_argument("--min-clip", type=int, default=500)
    ap.add_argument("--clip-window", type=int, default=500)
    ap.add_argument("--min-support", type=int, default=6)
    ap.add_argument("--edge-margin", type=int, default=20000,
                    help="ignore breakpoints within this distance of a contig end")
    ap.add_argument("--span-flank", type=int, default=2500,
                    help="read must align continuously across +/- this to count as spanning")
    ap.add_argument("--min-break-ratio", type=float, default=0.8,
                    help="clip / (clip + spanning); high = true mis-join, low = repeat edge")
    ap.add_argument("--merge-dist", type=int, default=10000)
    a = ap.parse_args()
    a.output_dir.mkdir(parents=True, exist_ok=True)

    lengths = read_fai(a.fai)
    bam = pysam.AlignmentFile(str(a.bam), "rb")

    depth_all = {}; het_all = {}; clip_all = {}
    for c, L in lengths.items():
        d, h = depth_het(bam, c, L, a.bin, a.min_dp, a.het_min)
        depth_all[c] = d; het_all[c] = h
        clip_all[c] = clip_positions(bam, c, a.min_clip)

    allbins = np.concatenate([depth_all[c] for c in lengths])
    gmd = float(np.median(allbins[allbins > 0])) if (allbins > 0).any() else 1.0

    preds = []
    post_rows = []
    for c, L in lengths.items():
        dr = depth_all[c] / gmd if gmd > 0 else depth_all[c]
        pc = collapse_hmm(dr, het_all[c], a)
        # collapse regions
        t = 0; nb = len(pc)
        while t < nb:
            if pc[t] >= a.collapse_post:
                s = t
                while t < nb and pc[t] >= a.collapse_post:
                    t += 1
                if t - s >= a.min_collapse_bins:
                    preds.append((c, (s + t) // 2 * a.bin, "collapse", round(float(pc[s:t].mean()), 3)))
            else:
                t += 1
        # breakpoints: sharp clip cluster THEN spanning-read validation (reject repeat edges)
        coll_bins = set(b for b in range(nb) if pc[b] >= a.collapse_post)
        for center, support in cluster_breakpoints(clip_all[c], a):
            if center < a.edge_margin or center > L - a.edge_margin:
                continue   # contig-end clips are edge artifacts, not mis-joins
            b_idx = min(center // a.bin, nb - 1)
            if b_idx in coll_bins:
                continue
            spans = span_count(bam, c, center, a.span_flank)
            break_ratio = support / (support + spans) if (support + spans) > 0 else 0.0
            if break_ratio < a.min_break_ratio:
                continue   # reads span continuously -> repeat edge, not a mis-join
            preds.append((c, center, "breakpoint", round(break_ratio, 3)))
        for b in range(nb):
            post_rows.append((c, b * a.bin, round(float(dr[b]), 3), round(float(het_all[c][b]), 4),
                              round(float(pc[b]), 3)))

    with open(a.output_dir / "predictions.tsv", "w", newline="") as h:
        w = csv.writer(h, delimiter="\t")
        w.writerow(["contig", "breakpoint", "type", "support"])
        for p in preds:
            w.writerow(p)
    with open(a.output_dir / "collapse_posteriors.tsv", "w", newline="") as h:
        w = csv.writer(h, delimiter="\t")
        w.writerow(["contig", "bin_start", "depth_ratio", "het", "P_collapse"])
        for r in post_rows:
            w.writerow(r)

    from collections import Counter
    tc = Counter(p[2] for p in preds)
    print(f"[done] gmd={gmd:.1f}x  {len(preds)} preds: " + ", ".join(f"{k}={v}" for k, v in tc.items()))


if __name__ == "__main__":
    main()
