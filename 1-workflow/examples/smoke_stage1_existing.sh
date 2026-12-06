#!/usr/bin/env bash
# Verify the archive-link workflow and checkpoint with synthetic inputs.
set -euo pipefail

root=$(cd "$(dirname "$0")/.." && pwd)
demo=$(mktemp -d)
trap 'rm -rf "$demo"' EXIT
mkdir -p "$demo/example data"
printf '>contig_1\nACGTTAGGACNNACCG\n>contig_2\nATGCAGTC\n' > "$demo/example data/contigs.fa"
printf 'contig_1 6 11 16\ncontig_2 8\n' > "$demo/example data/MboI_sites.txt"
printf '0 contig_1 1 0 16 contig_1 7 1\n' > "$demo/example data/merged_nodups.txt"
printf 'Synthetic archive-link placeholder\n' > "$demo/example data/inter_30.hic"
printf 'Synthetic archive-link placeholder\n' > "$demo/example data/review.hic"
printf '>contig_1 1 16\n>contig_2 2 8\n1 2\n' > "$demo/example data/review.assembly"

cat > "$demo/stage1.yaml" <<'YAML'
project_root: run
reads_dir: unused
sample: demo
threads: 1
purge_level: 0
restriction_enzyme: MboI
selected_gfa_suffix: hic.p_ctg.gfa
reads: {}
outputs:
  hifiasm_prefix: demo
  juicer_genome_id: demo
existing_assembly:
  fasta: example data/contigs.fa
  source_label: synthetic archive-link fixture
existing_hic:
  restriction_sites: example data/MboI_sites.txt
  merged_nodups: example data/merged_nodups.txt
  juicer_hic: example data/inter_30.hic
  three_dna_hic: example data/review.hic
  three_dna_assembly: example data/review.assembly
YAML

WASABI_CONFIG="$demo/stage1.yaml" snakemake --cores 1 --directory "$demo" \
  --snakefile "$root/assembly_pipeline/workflow/Snakefile"

test -s "$demo/run/checkpoints/01_juicebox_review_required.tsv"
test -L "$demo/run/results/02_hic_scaffold/3ddna/review.assembly"
grep -q $'^sequence_count\t2$' "$demo/run/results/01_hifiasm/demo.hic.p_ctg.stats.tsv"
grep -q $'^total_length\t24$' "$demo/run/results/01_hifiasm/demo.hic.p_ctg.stats.tsv"
printf '%s\n' 'Synthetic Stage 1 archive-link check passed.'
