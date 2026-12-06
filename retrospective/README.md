# Retrospective contig candidate screen

These research scripts flag positions for inspection in the initial wasabi primary contigs. The preserved run followed the historical assembly. Its candidate rows have their own contig coordinates and review categories. The chromosome groups reviewed in Fig. 1 are documented separately in the saved Juicebox layouts.

Use Python 3.10 or later, NumPy and pysam. Set `selected_contigs.fai` to the analyzed subset of the initial contig index. Align the HiFi reads to the same contigs and supply an indexed BAM. The Hi-C command accepts per-contig contacts as `contig pos1 pos2` or corresponding Juicer fields. Use one coordinate system throughout. The arguments below reproduce the recorded settings for the 50-kb Hi-C decay comparison, using 20 bins on each side and a 0.2 minimum relative LLR drop.

```bash
python3 retrospective/scripts/chromosaic_v2.py \
  --assembly initial_contigs.fa --fai selected_contigs.fai \
  --bam sorted_hifi.bam --output-dir qc/long_read

python3 retrospective/scripts/channel_hic_llr.py \
  --contacts intra_contig_contacts.txt --fai selected_contigs.fai \
  --bin 50000 --window 20 --min-drop-frac 0.2 --output-dir qc/hic

python3 retrospective/scripts/chromosaic_fuse.py \
  --breakpoints qc/long_read/predictions.tsv \
  --hic-breakpoints qc/hic/hic_breakpoints.tsv --output qc/ranked.tsv

python3 retrospective/scripts/annotate_candidates.py \
  --ranked qc/ranked.tsv --signals qc/long_read/collapse_posteriors.tsv \
  --output qc/review_candidates.tsv
```

The archived ranking contained 1,486 predictions. The classifying script retained the 42 candidates with a Hi-C LLR call within the fusion window. The recorded labels describe seven elevated-depth collapse candidates, 27 candidate junctions, seven low-depth candidates, and one low-depth/high-heterozygosity collapse candidate. These values summarize evidence for manual inspection. Both the ranking and the 42 review records were reproduced from the archived intermediate tables.

For inspection in a specific layout, project each contig boundary using the matching 3D-DNA layout. The following exporter uses signed ordering, includes gap lengths when encoded in the layout, and requires a single literal placement of each named contig. It reports both the global layout boundary and the scaffold-local boundary in base pairs. The matched contig and layout should be used for visualization with the corresponding map.

```bash
python3 retrospective/scripts/project_candidates.py \
  --assembly layout.assembly --candidates qc/review_candidates.tsv \
  --output qc/review_candidates_layout.tsv
```

Use an explicit fragment-to-source coordinate map before projecting split contigs. The older unsigned projection was retained in the laboratory audit as a record of the retrospective run. Its coordinates depend on that layout and require recalc for reversed entries. The released-package candidate here provides the signed projection utility.
