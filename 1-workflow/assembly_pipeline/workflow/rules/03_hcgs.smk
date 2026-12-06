rule hcgs_segment:
    input:
        sequence_lengths=HCGS_SEQUENCE_LENGTHS,
        busco_full_table=HCGS_BUSCO_FULL_TABLE,
        contacts=HCGS_CONTACTS,
        hifi_depth=HCGS_HIFI_DEPTH if HCGS_HIFI_DEPTH else [],
        ont_depth=HCGS_ONT_DEPTH if HCGS_ONT_DEPTH else []
    output:
        anchors=HCGS_ANCHORS,
        clusters=HCGS_CLUSTERS,
        matrix=HCGS_MATRIX,
        bed=HCGS_CANDIDATE_BED,
        report=HCGS_CANDIDATE_REPORT,
        homology_cluster_matrix=HCGS_HOMOLOGY_CLUSTER_MATRIX,
        homology_cluster_candidates=HCGS_HOMOLOGY_CLUSTER_CANDIDATES,
        homology_contig_matrix=HCGS_HOMOLOGY_CONTIG_MATRIX
    log:
        os.path.join(LOGS_DIR, "03_hcgs", "hcgs_segment.log")
    params:
        output_dir=HCGS_RESULTS_DIR,
        window_size=HCGS_WINDOW_SIZE,
        min_contacts=HCGS_MIN_CONTACTS,
        top_n_edges=HCGS_TOP_N_EDGES,
        depth_high_ratio=HCGS_DEPTH_HIGH_RATIO,
        ambiguous_top2_ratio=HCGS_AMBIGUOUS_TOP2_RATIO,
        hifi_depth_arg=HCGS_HIFI_DEPTH_ARG,
        ont_depth_arg=HCGS_ONT_DEPTH_ARG,
        homology_clusters_arg=HCGS_HOMOLOGY_CLUSTERS_ARG,
        homology_contigs_arg=HCGS_HOMOLOGY_CONTIGS_ARG,
        max_contacts_arg=HCGS_MAX_CONTACTS_ARG
    threads: 1
    shell:
        """
        mkdir -p "{HCGS_RESULTS_DIR}" "{LOGS_DIR}/03_hcgs"
        "{TOOLS[python]}" "{HCGS_SCRIPT}" \
          --sequence-lengths "{input.sequence_lengths}" \
          --busco-full-table "{input.busco_full_table}" \
          --contacts "{input.contacts}" \
          --output-dir "{params.output_dir}" \
          --window-size {params.window_size} \
          --min-contacts {params.min_contacts} \
          --top-n-edges-per-window {params.top_n_edges} \
          --depth-high-ratio {params.depth_high_ratio} \
          --ambiguous-top2-ratio {params.ambiguous_top2_ratio} \
          {params.hifi_depth_arg} \
          {params.ont_depth_arg} \
          {params.homology_clusters_arg} \
          {params.homology_contigs_arg} \
          {params.max_contacts_arg} > "{log}" 2>&1
        """
