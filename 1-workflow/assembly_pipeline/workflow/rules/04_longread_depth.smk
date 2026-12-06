rule longread_window_depth:
    input:
        fasta=SELECTED_FASTA,
        fai=SELECTED_FASTA_FAI,
        reads=lambda wildcards: LONGREAD_DEPTH_READS[wildcards.read_type]
    output:
        depth=os.path.join(LONGREAD_DEPTH_RESULTS_DIR, "{read_type}.window_depth.tsv")
    log:
        os.path.join(LOGS_DIR, "03_hcgs_depth", "{read_type}.window_depth.log")
    params:
        preset=lambda wildcards: LONGREAD_DEPTH_PRESETS[wildcards.read_type],
        window_size=LONGREAD_DEPTH_WINDOW_SIZE,
        min_alignment_length=LONGREAD_DEPTH_MIN_ALIGNMENT_LENGTH
    threads: LONGREAD_DEPTH_THREADS
    wildcard_constraints:
        read_type="hifi|ont"
    shell:
        """
        mkdir -p "{LONGREAD_DEPTH_RESULTS_DIR}" "{LOGS_DIR}/03_hcgs_depth"
        set -o pipefail
        "{TOOLS[minimap2]}" -t {threads} -x {params.preset} "{input.fasta}" "{input.reads}" 2> "{log}" \
          | "{TOOLS[python]}" "{PAF_WINDOW_DEPTH_SCRIPT}" \
              --sequence-lengths "{input.fai}" \
              --output "{output.depth}" \
              --window-size {params.window_size} \
              --min-alignment-length {params.min_alignment_length} >> "{log}" 2>&1
        """
