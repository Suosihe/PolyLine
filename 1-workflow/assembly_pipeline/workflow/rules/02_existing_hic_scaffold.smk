def _replace_symlink(source, result):
    source_path = Path(source)
    result_path = Path(result)
    if not source_path.is_file() or source_path.stat().st_size == 0:
        raise FileNotFoundError("Existing source is missing or empty: {}".format(source_path))
    result_path.parent.mkdir(parents=True, exist_ok=True)
    if result_path.exists() or result_path.is_symlink():
        result_path.unlink()
    os.symlink(source_path, result_path)


rule existing_juicer_outputs:
    input:
        fasta=SELECTED_FASTA,
        chrom_sizes=SELECTED_CHROM_SIZES,
        source_sites=EXISTING_HIC["restriction_sites"],
        source_merged=EXISTING_HIC["merged_nodups"],
        source_hic=EXISTING_HIC["juicer_hic"]
    output:
        sites=JUICER_SITES,
        merged=JUICER_MERGED_NODUPS,
        hic_manifest=JUICER_HIC_MANIFEST
    run:
        _replace_symlink(EXISTING_HIC["restriction_sites"], output.sites)
        _replace_symlink(EXISTING_HIC["merged_nodups"], output.merged)

        hic_source = EXISTING_HIC.get("juicer_hic")
        if not hic_source:
            raise ValueError("existing_hic.juicer_hic is required for existing mode")
        hic_result = Path(JUICER_RESULTS_DIR) / Path(hic_source).name
        _replace_symlink(hic_source, hic_result)

        with open(output.hic_manifest, "w", encoding="utf-8") as handle:
            handle.write("source\tresult\n")
            handle.write("{}\t{}\n".format(hic_source, hic_result))


rule existing_3ddna_outputs:
    input:
        merged=JUICER_MERGED_NODUPS,
        hic_manifest=JUICER_HIC_MANIFEST,
        source_hic=EXISTING_HIC["three_dna_hic"],
        source_assembly=EXISTING_HIC["three_dna_assembly"],
        source_extra=EXISTING_HIC.get("extra_files", [])
    output:
        hic=THREEDNA_REVIEW_HIC,
        assembly=THREEDNA_REVIEW_ASSEMBLY,
        manifest=THREEDNA_MANIFEST
    run:
        _replace_symlink(EXISTING_HIC["three_dna_hic"], output.hic)
        _replace_symlink(EXISTING_HIC["three_dna_assembly"], output.assembly)

        with open(output.manifest, "w", encoding="utf-8") as handle:
            handle.write("kind\tsource\tresult\n")
            handle.write("hic\t{}\t{}\n".format(EXISTING_HIC["three_dna_hic"], output.hic))
            handle.write("assembly\t{}\t{}\n".format(EXISTING_HIC["three_dna_assembly"], output.assembly))
            for source in EXISTING_HIC.get("extra_files", []):
                result = Path(THREEDNA_RESULTS_DIR) / Path(source).name
                _replace_symlink(source, result)
                handle.write("extra\t{}\t{}\n".format(source, result))


rule hic_scaffold_summary:
    input:
        juicer_manifest=JUICER_HIC_MANIFEST,
        merged=JUICER_MERGED_NODUPS,
        review_hic=THREEDNA_REVIEW_HIC,
        review_assembly=THREEDNA_REVIEW_ASSEMBLY,
        three_dna_manifest=THREEDNA_MANIFEST
    output:
        report=HIC_SCAFFOLD_SUMMARY
    run:
        Path(output.report).parent.mkdir(parents=True, exist_ok=True)
        with open(output.report, "w", encoding="utf-8") as handle:
            handle.write("# Existing Hi-C Scaffolding Summary\n\n")
            handle.write("- mode: `existing_hic`\n")
            handle.write("- source merged nodups: `{}`\n".format(EXISTING_HIC["merged_nodups"]))
            handle.write("- linked merged nodups: `{}`\n".format(input.merged))
            handle.write("- Juicer `.hic` manifest: `{}`\n".format(input.juicer_manifest))
            handle.write("- source 3D-DNA `.hic`: `{}`\n".format(EXISTING_HIC["three_dna_hic"]))
            handle.write("- linked 3D-DNA `.hic`: `{}`\n".format(input.review_hic))
            handle.write("- source 3D-DNA `.assembly`: `{}`\n".format(EXISTING_HIC["three_dna_assembly"]))
            handle.write("- linked 3D-DNA `.assembly`: `{}`\n".format(input.review_assembly))
            handle.write("- 3D-DNA manifest: `{}`\n".format(input.three_dna_manifest))
