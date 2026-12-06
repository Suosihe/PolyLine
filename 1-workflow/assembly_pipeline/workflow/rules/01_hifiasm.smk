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


rule hifiasm_initial:
    input:
        validation=INPUT_VALIDATION_TSV
    output:
        gfa=SELECTED_GFA
    log:
        os.path.join(LOGS_DIR, "01_hifiasm", "hifiasm.log")
    params:
        prefix=HIFIASM_PREFIX_PATH,
        hifi=os.path.join(READS_DIR, READS["hifi"]),
        ont_ul=os.path.join(READS_DIR, READS["ont_ul"]),
        hic_r1=os.path.join(READS_DIR, READS["hic_r1"]),
        hic_r2=os.path.join(READS_DIR, READS["hic_r2"])
    threads: THREADS
    shell:
        """
        mkdir -p "{HIFIASM_WORK_DIR}" "{LOGS_DIR}/01_hifiasm"
        "{TOOLS[hifiasm]}" -o "{params.prefix}" -t "{threads}" -l "{PURGE_LEVEL}" \
          --ul "{params.ont_ul}" \
          --h1 "{params.hic_r1}" \
          --h2 "{params.hic_r2}" \
          "{params.hifi}" > "{log}" 2>&1
        test -s "{output.gfa}"
        """


rule gfa_to_fasta:
    input:
        gfa=SELECTED_GFA
    output:
        fasta=SELECTED_FASTA
    log:
        os.path.join(LOGS_DIR, "01_hifiasm", "gfa_to_fasta.log")
    threads: 1
    shell:
        """
        mkdir -p "{HIFIASM_RESULTS_DIR}" "{LOGS_DIR}/01_hifiasm"
        "{TOOLS[python]}" "{GFA_TO_FASTA_SCRIPT}" "{input.gfa}" "{output.fasta}" > "{log}" 2>&1
        test -s "{output.fasta}"
        """


rule fasta_index:
    input:
        fasta=SELECTED_FASTA
    output:
        fai=SELECTED_FASTA_FAI
    log:
        os.path.join(LOGS_DIR, "01_hifiasm", "fasta_index.log")
    threads: 1
    shell:
        """
        "{TOOLS[samtools]}" faidx "{input.fasta}" > "{log}" 2>&1
        test -s "{output.fai}"
        """


rule chrom_sizes:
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


rule fasta_stats:
    input:
        fasta=SELECTED_FASTA
    output:
        stats=SELECTED_STATS
    log:
        os.path.join(LOGS_DIR, "01_hifiasm", "fasta_stats.log")
    threads: 1
    shell:
        """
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
            handle.write("# hifiasm Assembly Summary\n\n")
            handle.write("- selected GFA: `{}`\n".format(SELECTED_GFA))
            handle.write("- selected FASTA: `{}`\n".format(input.fasta))
            handle.write("- FASTA index: `{}`\n".format(input.fai))
            handle.write("- hifiasm log: `{}`\n".format(os.path.join(LOGS_DIR, "01_hifiasm", "hifiasm.log")))
            handle.write("\n## Statistics\n\n")
            handle.write("```text\n")
            handle.write(stats_text + "\n")
            handle.write("```\n")
