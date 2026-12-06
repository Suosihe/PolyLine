# Assembly validation

## Source tables

`phase_windows/` contains the historical window summaries for all 14 representative Ejap1222 `_1` chromosomes. A2 and B2 are the two examples shown in Fig. 1c. The original plotting rule retained windows with more than 100 informative records and took the larger of the two phased-genotype fractions. The horizontal coordinate is `Start_Pos` in Mb. `A2_B2_HiFi_read_counts.tsv` contains the historical 1-Mb HiFi read counts for all four A2 and B2 pseudomolecules shown above the contact maps. Here `bin` is the zero-based bin index.

The Hi-C maps and collinearity illustrations were assembled separately into the figure artwork. The count and phase tables are provided directly for quantitative reproduction.

## Recover the HiFi bin counts

The archived counting script reads the four-column input `hifi_ej2.tsv` in the order read ID, chromosome, position and score. It retains read IDs with one input record and assigns each retained position to its 1-Mb bin with integer division. Run the script in a working directory containing that input. The original full count table was verified against the local plotting input. Figure 1c uses the four A2 and B2 series extracted from that table.

```sh
python3 /path/to/assembly_validation/legacy/count_reads.py
awk 'NR == 1 || $1 ~ /^[AB]2_[12]$/' chromosome_bin_counts.tsv > A2_B2_HiFi_read_counts.tsv
```

## Replay the ratio panels from the tables

Run with R 4 or later from the parent directory. The script writes the 757 Figure 1c points, the 14-chromosome summary and a plot of the two tracks.

```sh
Rscript assembly_validation/replay_phase_ratio.R assembly_validation reproduced_phase_ratio
```

Of 6,435 archived window rows, 6,201 meet the display criteria in the 14-chromosome set. A2 has 466 displayed windows with a median ratio of 0.999265. B2 has 291 with a median of 0.999150.

## Recover the historical tables from phased variants

The study aligned and called HiFi variants on the 14 representative `_1` sequences of Ejap1222. The archived VCF header identifies Clair3 v1.0.10 with the `hifi_revio` model. The original ONT route used HapCUT2 for read-backed phase blocks, then used those blocks as input to WhatsHap 2.3. The original WhatsHap run supplied a HiFi BAM whose sample label differed from the VCF label, leaving the ONT-derived blocks as the effective read-backed phasing input. The relevant run commands are illustrated below with study paths replaced by named inputs. Each BAM and VCF is restricted to the representative chromosome.

```sh
extractHAIRS --bam "$ONT_BAM" --pacbio 1 --VCF "$CALLS" --out ont.frag \
  --maxIS 30000000 --ref "$ONE_CHROMOSOME_REFERENCE"
HAPCUT2 --fragments ont.frag --VCF "$CALLS" --output ont.hap --lr 1
cut -f 1-11 ont.hap > ont.hap.cut
whatshap hapcut2vcf "$CALLS" ont.hap.cut -o ont.prior.vcf
whatshap phase --reference "$EJAP1222_1_REFERENCE" "$CALLS" ont.prior.vcf \
  "$HIFI_BAM" -o ont.whatshap.phased.vcf
```

The two Python scripts in `legacy/` are the archived interval and window scripts. They expect the study's single-sample phased VCF encoding and require pandas. The window script filters records with a PS field and QUAL > 10. The interval script additionally splits on change of phase-set identifier and a majority-orientation rule across 11 successive retained entries, then keeps intervals of at least 100 entries. The nominal windows are 1 Mb wide, start 100 kb apart within each interval and truncate at the interval endpoint. The table records both phased-genotype fractions and their denominator. Windows can overlap, and their phase orientation can reset at interval boundaries. The resulting ratios summarize orientation within the selected windows. A switch-error analysis requires a separate reference phasing.

```sh
python3 assembly_validation/legacy/analyze_phasing_ps2.py \
  ont.whatshap.phased.vcf replay.intervals.tsv 11 100
python3 assembly_validation/legacy/analyze_phasing_improved2.py \
  ont.whatshap.phased.vcf replay.intervals.tsv replay.windows.tsv 1000000 100000
```

Both steps regenerated the archived A2 and B2 interval and window tables byte for byte using the corresponding historical phased VCFs. A replay from phased variants requires the coordinate-matched VCF and the Ejap1222 `_1` reference. The archived A2 and B2 interval tables are included to support replay from that point.


## Read-group sensitivity check

The `A2_B2_phase_comparison.tsv` gives the historical and corrected values. The repeat run kept WhatsHap 2.3, the same reference, Clair3 variant VCF, ONT HapCUT2 VCF and chromosome-specific HiFi BAM. The command below admits reads from the one sample despite the different original sample label.

```sh
whatshap phase --ignore-read-groups --reference "$reference" -o "$output_vcf" \
  "$clair3_vcf" "$ont_phase_vcf" "$hifi_bam"
```

The archive interval and window scripts above were rerun on each output. The A2 and B2 medians among windows with more than 100 informative variants were 0.999851 and 0.999814, respectively. The main and supplementary artwork use the archived source tables.
