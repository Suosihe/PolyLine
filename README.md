# PolyLine

Scripts for the three stages of the wasabi genome assembly shown in Fig. 1.

## Identify collapsed regions

Stage 1 builds the initial contigs and prepares the Hi-C contact map and layout for review in Juicebox. The read-depth and contact analyses flag candidate regions for inspection. [Stage 1 workflow](assembly_pipeline/workflow/Snakefile) · [Initial assembly commands](historical/README.md#initial-contigs-and-hi-c-review) · [Candidate screening](retrospective/README.md)

## Local assembly

Of the 17 major scaffolds reviewed in Juicebox, six already represented separate chromosome copies and formed three pairs. Each of the other 11 groups was represented by a single scaffold with severe collapse in repetitive regions. For these groups, the scripts recruit HiFi and ONT reads, reassemble the reads locally and prepare the Hi-C layouts for curation. [Local assembly commands](historical/README.md#scaffold-group-recruitment) · [Assembly layouts](assembly_history/README.md)

## Assembly validation

The validation scripts count HiFi reads in 1-Mb bins, summarize phase orientation in windows and draw the A2 and B2 tracks. The reference QC script counts ambiguous bases and compares their locations with repeat-associated intervals. [Assembly validation](assembly_validation/README.md) · [Reference QC](reference_qc/README.md)
