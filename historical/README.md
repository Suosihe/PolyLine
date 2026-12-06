# Recorded wasabi assembly commands

The archived initial contig set is named `euulhl0.hic.p_ctg.fasta`. The first chromosome-scale draft used the archived 3D-DNA review pair and a manually edited layout. The following commands are portable transcriptions of recorded steps, with input filenames supplied by the user. Refer to Supplementary Note 1 for the reviewed scaffold groups, curated corrections and assembly versions.

## Initial contigs and Hi-C review

The initial hifiasm 0.19.8-r603 command used 40 threads and purge level 0. The CPU Juicer run used MboI and BWA-MEM 0.7.17-r1188. The archived 3D-DNA post-review command consumed the manually edited layout and the original contig reference. The reviewed draft `euulhl0.hic.p_ctg.FINAL.fasta` was used as the target for the July 2024 remappings.

```bash
hifiasm -o euulhl0 -t 40 -l 0 --ul ul_ont.fastq.gz \
  --h1 hic_R1.fastq.gz --h2 hic_R2.fastq.gz hifi.fastq

bash run-asm-pipeline-post-review.sh \
  -r euulhl0.hic.p_ctg.0.review.assembly \
  euulhl0.hic.p_ctg.fasta merged_nodups.txt
```

Run the second command after producing and reviewing the initial 3D-DNA/Juicebox layout. Use its corresponding same-build contig reference and contact file.

## Scaffold-group recruitment

The July 2024 PBS job logs record minimap2 2.28-r1209 and the following presets. The HiFi mapping input was the HiFi FASTA. The extraction step used the corresponding original HiFi FASTQ with matching read IDs. The ONT mapping input was `pass.all.fq.gz`.

```bash
minimap2 -x map-hifi -t 40 euulhl0.hic.p_ctg.FINAL.fasta sk_hifi.fasta > all_HiFi.paf
minimap2 -x map-ont -t 40 euulhl0.hic.p_ctg.FINAL.fasta pass.all.fq.gz > all_ONT.paf
```

The read recruitment scripts convert PAF alignments to tables, rank reads by mapping quality and matching bases, and generate scaffold-group read lists. [Read recruitment shell script](https://github.com/Suosihe/PolyLine/blob/36a69b845511916639fdb6ccae85175c201d94a5/find_reads.sh) · [Read ranking script](https://github.com/Suosihe/PolyLine/blob/36a69b845511916639fdb6ccae85175c201d94a5/filter_ONT_HiFi.R) · [Group-specific selection variants](https://github.com/Suosihe/PolyLine/blob/36a69b845511916639fdb6ccae85175c201d94a5/filter_ONT_HiFi2.R)

Supply those lists to `extract_group_reads.py`, one FASTQ read identifier per line. Install seqtk and make it available on PATH or pass `--seqtk` with its executable path. The release helper runs the historical `seqtk subseq` extraction.

```bash
python3 historical/extract_group_reads.py \
  --hifi hifi.fastq --hifi-names HiFi_10.name \
  --ont pass.all.fq.gz --ont-names ONT_10.name \
  --output-dir group10-reads
```

The `10` example refers to `HiC_scaffold_10` (CS11 in Fig. 1a), one of the 11 single-scaffold groups that required collapse resolution. The associated Hi-C mate sets must match the same scaffold group. Use their archived pairing and group membership.

## Local assembly and operator review

Archived local hifiasm scripts include purge-level-2 runs. The `EU10l2` run used hifiasm 0.19.9-r616 and the HiFi and ONT reads and matched Hi-C mates from the group. The corresponding merged local contig FASTA was passed to Juicer in assembly mode with MboI.

```bash
hifiasm -o EU10l2 -t 5 -l 2 \
  --ul group10-reads/ONT.fastq \
  --h1 SK-hic_R1_10.fastq --h2 SK-hic_R2_10.fastq \
  group10-reads/HiFi.fastq
```

The August 2024 EU10 re-scaffolding log records 3D-DNA 180922 with `-r 0`, using the local merged contigs and a filtered contact file. The historical Perl helper filters listed contig pairs in either orientation from a Juicer `merged_nodups.txt` file. The pair list is a record of operator review and depends on the exact contig names and reference version.

```bash
perl historical/remove_pair.pl EU10.pair.tsv local_merged_nodups.txt > filtered_merged_nodups.txt
bash run-asm-pipeline.sh -r 0 EU10l2.merge.fasta filtered_merged_nodups.txt
```

The preserved local assembly commands use multiple review rounds. The reviewed layouts supply the contig ordering and orientation for the post-review runs. The affected gaps were handled as needed using local debris contigs, ONT reads or HiFi reads and TGS-GapCloser. The selected and curated results were incorporated into Ejap1222. Ejap0415 contains later coordinate updates. Choose the matching full phased or representative sequence set for downstream work. Use the curated coordinate crosswalk when projecting results between builds.
