#!/usr/bin/env python3
"""ChroMosaic Hi-C channel — contact-decay likelihood-ratio breakpoint detector.

For each candidate position x on a contig, compares two models for the Hi-C
contacts that cross x:
  H0 (continuous locus): cross-junction contact counts follow the genome-wide
       distance-decay law f(d) ~ d^-alpha estimated from intra-contig contacts.
  H1 (chimeric junction): the two flanks are independent; cross-junction contacts
       reduce to a flat background rate.
LLR(x) = sum over crossing bin-pairs [ logP(obs | H0) - logP(obs | H1) ]  (Poisson).
A sharp negative dip in LLR marks a true junction.

INPUT: a contacts file in juicer `merged_nodups` short form or a simple
`chrom1 pos1 chrom2 pos2 [count]` TSV.

NOTE: requires Hi-C data mapped to the SAME assembly. It is NOT exercised by the
HiFi-only benchmark; run it on a real assembly + merged_nodups, or after adding a
Hi-C read simulator to the benchmark.
"""

from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import numpy as np


def read_fai(path):
    return {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(path) if l.strip()}


def parse_contacts(path, binsize, lengths):
    """Return intra-contig binned contact matrices: contig -> dict[(i,j)] = count."""
    intra = defaultdict(lambda: defaultdict(float))
    decay = defaultdict(float)        # bin-distance -> total count (for f(d))
    decay_n = defaultdict(int)
    for line in open(path):
        f = line.split()
        if len(f) < 3:
            continue
        # formats: 3-col intra "contig p1 p2"; 4-col "c1 p1 c2 p2"; merged_nodups (8+ col)
        try:
            if len(f) == 3:
                c1, p1, c2, p2 = f[0], int(f[1]), f[0], int(f[2])
            elif len(f) >= 8 and f[2].isalpha() is False:
                c1, p1, c2, p2 = f[1], int(f[2]), f[5], int(f[6])
            else:
                c1, p1, c2, p2 = f[0], int(f[1]), f[2], int(f[3])
        except (ValueError, IndexError):
            continue
        if c1 != c2 or c1 not in lengths:
            continue
        i, j = p1 // binsize, p2 // binsize
        if i == j:
            continue
        key = (min(i, j), max(i, j))
        intra[c1][key] += 1.0
        d = abs(i - j)
        decay[d] += 1.0
        decay_n[d] += 1
    return intra, decay, decay_n


def fit_decay(decay, lengths, binsize, maxd):
    """EXPECTED contacts PER bin-pair at bin-distance d = total / #pairs_at_d.
    (Previously used the genome-wide total, which is wrong by ~10^6 and flattens LLR.)"""
    nbins = [(L + binsize - 1) // binsize for L in lengths.values()]
    npairs = {}
    for d in range(1, maxd + 1):
        npairs[d] = sum(max(0, nb - d) for nb in nbins)
    f = {}
    for d in range(1, maxd + 1):
        if npairs.get(d, 0) > 0:
            f[d] = decay.get(d, 0.0) / npairs[d]
    return f


def llr_profile(contig, mat, nbins, fmean, window, bg):
    """LLR(x) at each bin boundary x using crossing pairs within +/- window bins."""
    llr = np.zeros(nbins)
    for x in range(1, nbins):
        s = 0.0
        for i in range(max(0, x - window), x):
            for j in range(x, min(nbins, x + window)):
                d = j - i
                obs = mat.get((i, j), 0.0)
                lam0 = max(fmean.get(d, bg), 1e-6)   # expected under continuity
                lam1 = bg                            # expected under independence
                # Poisson log-likelihood difference
                s += (obs * math.log(lam0 / lam1) - (lam0 - lam1))
        llr[x] = s
    return llr


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--contacts", required=True, type=Path)
    ap.add_argument("--fai", required=True, type=Path)
    ap.add_argument("--output-dir", required=True, type=Path)
    ap.add_argument("--bin", type=int, default=50000)
    ap.add_argument("--window", type=int, default=20, help="crossing window in bins")
    ap.add_argument("--dip-z", type=float, default=3.0, help="(unused; kept for compat)")
    ap.add_argument("--min-drop-frac", type=float, default=0.2,
                    help="min LLR drop as a fraction of the contig's LLR range to call a break")
    args = ap.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    lengths = read_fai(args.fai)
    intra, decay, _ = parse_contacts(args.contacts, args.bin, lengths)
    fmean = fit_decay(decay, lengths, args.bin, args.window + 2)
    # background per bin-pair = expected at the largest modelled distance (decayed floor)
    bg = max(min(fmean.values()) if fmean else 1e-3, 1e-3) if fmean else 1e-3

    preds = []
    with open(args.output_dir / "hic_llr_profile.tsv", "w", newline="") as h:
        w = csv.writer(h, delimiter="\t")
        w.writerow(["contig", "bin_start", "llr"])
        for c, L in lengths.items():
            nbins = (L + args.bin - 1) // args.bin
            if c not in intra or nbins < 3:
                continue
            llr = llr_profile(c, intra[c], nbins, fmean, args.window, bg)
            for b in range(nbins):
                w.writerow([c, b * args.bin, round(float(llr[b]), 3)])
            # LLR is STEP-shaped (high in a contiguous block, low across a break),
            # so a junction is a steep DROP. Use absolute drop relative to the contig's
            # LLR range (robust; z-on-gradient is inflated by the start-of-block ramp).
            grad = np.diff(llr)
            rng = float(llr.max() - llr.min())
            thr = -max(args.min_drop_frac * rng, 1.0)
            if len(grad) >= 3 and rng > 0:
                for i in range(1, len(grad) - 1):
                    if grad[i] <= thr and grad[i] <= grad[i - 1] and grad[i] <= grad[i + 1]:
                        score = round(float(-grad[i] / rng), 3)
                        preds.append((c, (i + 1) * args.bin, "hic_decay_break", score))

    with open(args.output_dir / "hic_breakpoints.tsv", "w", newline="") as h:
        w = csv.writer(h, delimiter="\t")
        w.writerow(["contig", "breakpoint", "type", "z"])
        for p in preds:
            w.writerow(p)
    print(f"[done] {len(preds)} Hi-C decay-break predictions -> {args.output_dir}/hic_breakpoints.tsv")


if __name__ == "__main__":
    main()
