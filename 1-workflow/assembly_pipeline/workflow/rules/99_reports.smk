rule juicebox_checkpoint:
    input:
        fasta=SELECTED_FASTA,
        hic=THREEDNA_REVIEW_HIC,
        assembly=THREEDNA_REVIEW_ASSEMBLY
    output:
        tsv=CHECKPOINT_TSV,
        md=CHECKPOINT_MD
    log:
        os.path.join(LOGS_DIR, "02_hic_scaffold", "juicebox_checkpoint.log")
    params:
        reviewed_dir=REVIEWED_DIR,
        command="snakemake -s workflow/Snakefile --cores 40"
    threads: 1
    shell:
        """
        mkdir -p "{CHECKPOINTS_DIR}" "{REPORTS_DIR}" "{LOGS_DIR}/02_hic_scaffold"
        "{TOOLS[python]}" "{CHECKPOINT_SCRIPT}" \
          --assembly-fasta "{input.fasta}" \
          --hic-file "{input.hic}" \
          --assembly-file "{input.assembly}" \
          --output-tsv "{output.tsv}" \
          --output-md "{output.md}" \
          --reviewed-dir "{params.reviewed_dir}" \
          --command "{params.command}" > "{log}" 2>&1
        """
