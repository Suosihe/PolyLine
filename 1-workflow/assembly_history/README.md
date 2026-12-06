# Archived assembly layouts and coordinate records

The first-pass layouts and indices in `reference/` record the reviewed Juicer and 3D-DNA stage. The initial primary contig reference has 1,156 sequences. The reviewed scaffold index has 647 records. The 17 major scaffolds tracked for curation define 14 chromosome groups. Six of these scaffolds already represented separate chromosome copies and make up CS1, CS2 and CS10 (two scaffolds per group). The other 11 groups each started with one scaffold with severe collapse in repetitive regions and underwent targeted local reassembly.

The 14 files in `local_final/` are the December 2024 `.FINAL.assembly` layouts selected for the local checking pass. The seven `*.1219.review.assembly` files in `local_reviewed_december/` are available manual edits from that pass. Each layout is used with its matching local contigs and Hi-C contact file. Contig orientations are signed. Gap closure and final name assignment follow the saved contact-map review. See the commands in `historical/` and the name crosswalk in Supplementary Table 2.

The initial FASTA indices, Ejap1222 and Ejap0415 indices, and the Ejap0415 A5 review and conversion records are in `reference/`. Old and revised A5 records can have identical lengths. The region map and alignment are useful when transferring coordinates between assembly versions.

The `sources.tsv` checksums identify byte-for-byte archival snapshots. The layout and FASTA-index files contain no sequence reads.
