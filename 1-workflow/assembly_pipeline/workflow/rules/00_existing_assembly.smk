rule validate_inputs:
    output:
        tsv=INPUT_VALIDATION_TSV,
        report=INPUT_VALIDATION_REPORT
    log:
        os.path.join(LOGS_DIR, "input_validation.log")
    params:
        project_root=PROJECT_ROOT,
        reads_dir=READS_DIR,
        read_args=READ_ARGS,
        tool_args=TOOL_ARGS,
        sample=SAMPLE,
        genome_id=JUICER_GENOME_ID
    threads: 1
    shell:
        """
        mkdir -p "{RESULTS_DIR}" "{REPORTS_DIR}" "{LOGS_DIR}"
        "{TOOLS[python]}" "{CHECK_INPUTS_SCRIPT}" \
          --project-root "{params.project_root}" \
          --reads-dir "{params.reads_dir}" \
          {params.read_args} \
          {params.tool_args} \
          --output-tsv "{output.tsv}" \
          --output-report "{output.report}" \
          --threads "{THREADS}" \
          --sample "{params.sample}" \
          --genome-id "{params.genome_id}" > "{log}" 2>&1
        """


rule existing_assembly_fasta:
    input:
        validation=INPUT_VALIDATION_TSV,
        source=EXISTING_ASSEMBLY["fasta"]
    output:
        fasta=SELECTED_FASTA
    threads: 1
    shell:
        """
        mkdir -p "{HIFIASM_RESULTS_DIR}"
        test -s "{input.source}"
        rm -f "{output.fasta}"
        ln -s "{input.source}" "{output.fasta}"
        test -s "{output.fasta}"
        """


rule existing_fasta_index:
    input:
        fasta=SELECTED_FASTA
    output:
        fai=SELECTED_FASTA_FAI
    log:
        os.path.join(LOGS_DIR, "01_hifiasm", "fasta_index.log")
    threads: 1
    shell:
        """
        mkdir -p "{LOGS_DIR}/01_hifiasm"
        "{TOOLS[samtools]}" faidx "{input.fasta}" > "{log}" 2>&1
        test -s "{output.fai}"
        """


rule existing_chrom_sizes:
    input:
        fai=SELECTED_FASTA_FAI
    output:
        sizes=SELECTED_CHROM_SIZES
    threads: 1
    shell:
        """
        "{TOOLS[awk]}" 'BEGIN{{OFS="\\t"}} {{print $1,$2}}' "{input.fai}" > "{output.sizes}"
        test -s "{output.sizes}"
        """


rule existing_fasta_stats:
    input:
        fasta=SELECTED_FASTA
    output:
        stats=SELECTED_STATS
    log:
        os.path.join(LOGS_DIR, "01_hifiasm", "fasta_stats.log")
    threads: 1
    shell:
        """
        mkdir -p "{LOGS_DIR}/01_hifiasm"
        "{TOOLS[python]}" "{FASTA_STATS_SCRIPT}" "{input.fasta}" "{output.stats}" > "{log}" 2>&1
        test -s "{output.stats}"
        """


rule hifiasm_summary:
    input:
        validation=INPUT_VALIDATION_TSV,
        fasta=SELECTED_FASTA,
        fai=SELECTED_FASTA_FAI,
        stats=SELECTED_STATS
    output:
        report=HIFIASM_SUMMARY
    run:
        Path(output.report).parent.mkdir(parents=True, exist_ok=True)
        with open(input.stats, encoding="utf-8") as stats_handle:
            stats_text = stats_handle.read().strip()
        with open(output.report, "w", encoding="utf-8") as handle:
            handle.write("# Existing Assembly Summary\n\n")
            handle.write("- mode: `existing_assembly`\n")
            handle.write("- source FASTA: `{}`\n".format(EXISTING_ASSEMBLY["fasta"]))
            handle.write("- linked FASTA: `{}`\n".format(input.fasta))
            handle.write("- FASTA index: `{}`\n".format(input.fai))
            handle.write("- source label: `{}`\n".format(EXISTING_ASSEMBLY.get("source_label", "")))
            handle.write("\n## Statistics\n\n")
            handle.write("```text\n")
            handle.write(stats_text + "\n")
            handle.write("```\n")
