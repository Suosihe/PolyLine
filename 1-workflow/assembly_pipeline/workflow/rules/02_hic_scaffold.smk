rule prepare_juicer_sites:
    input:
        fasta=SELECTED_FASTA,
        chrom_sizes=SELECTED_CHROM_SIZES
    output:
        sites=JUICER_SITES
    log:
        os.path.join(LOGS_DIR, "02_hic_scaffold", "generate_site_positions.log")
    params:
        work_dir=os.path.join(JUICER_WORK_DIR, "restriction_sites")
    threads: 1
    shell:
        """
        mkdir -p "{params.work_dir}" "{JUICER_RESULTS_DIR}" "{LOGS_DIR}/02_hic_scaffold"
        cd "{params.work_dir}"
        "{TOOLS[generate_site_positions]}" "{RESTRICTION_ENZYME}" "{JUICER_GENOME_ID}" "{input.fasta}" > "{log}" 2>&1
        site_file="{JUICER_GENOME_ID}_{RESTRICTION_ENZYME}.txt"
        test -s "$site_file"
        cp "$site_file" "{output.sites}"
        test -s "{output.sites}"
        """


rule bwa_index_for_juicer:
    input:
        fasta=SELECTED_FASTA
    output:
        marker=SELECTED_FASTA_BWA_INDEX_DONE
    log:
        os.path.join(LOGS_DIR, "02_hic_scaffold", "bwa_index.log")
    threads: THREADS
    shell:
        """
        mkdir -p "{LOGS_DIR}/02_hic_scaffold"
        "{TOOLS[bwa]}" index -a bwtsw "{input.fasta}" > "{log}" 2>&1
        test -s "{input.fasta}.bwt"
        touch "{output.marker}"
        """


rule run_juicer_assembly:
    input:
        validation=INPUT_VALIDATION_TSV,
        fasta=SELECTED_FASTA,
        chrom_sizes=SELECTED_CHROM_SIZES,
        sites=JUICER_SITES,
        bwa_index=SELECTED_FASTA_BWA_INDEX_DONE
    output:
        marker=JUICER_DONE
    log:
        os.path.join(LOGS_DIR, "02_hic_scaffold", "juicer.log")
    params:
        work_dir=JUICER_WORK_DIR,
        fastq_dir=os.path.join(JUICER_WORK_DIR, "fastq"),
        hic_r1=os.path.join(READS_DIR, READS["hic_r1"]),
        hic_r2=os.path.join(READS_DIR, READS["hic_r2"]),
        juicer_dir_arg="-D " + shlex.quote(OPTIONS["juicer_dir"]) if OPTIONS.get("juicer_dir") else "",
        bwa_dir=str(Path(TOOLS["bwa"]).expanduser().absolute().parent) if "/" in TOOLS["bwa"] else "",
        mode_arg=OPTIONS.get("juicer_mode_arg", ""),
        extra=OPTIONS.get("juicer_extra_args", "")
    threads: THREADS
    shell:
        """
        mkdir -p "{params.work_dir}" "{params.fastq_dir}" "{LOGS_DIR}/02_hic_scaffold"
        ln -sf "{params.hic_r1}" "{params.fastq_dir}/{SAMPLE}_R1.fastq.gz"
        ln -sf "{params.hic_r2}" "{params.fastq_dir}/{SAMPLE}_R2.fastq.gz"
        if [ -n "{params.bwa_dir}" ]; then
            export PATH="{params.bwa_dir}:$PATH"
        fi
        "{TOOLS[juicer]}" \
          -d "{params.work_dir}" \
          -g "{JUICER_GENOME_ID}" \
          -s "{RESTRICTION_ENZYME}" \
          -z "{input.fasta}" \
          -p "{input.chrom_sizes}" \
          -y "{input.sites}" \
          {params.juicer_dir_arg} \
          -t "{threads}" \
          {params.mode_arg} {params.extra} > "{log}" 2>&1
        merged="{params.work_dir}/aligned/merged_nodups.txt"
        test -s "$merged"
        printf '%s\n' "$merged" > "{output.marker}"
        """


rule collect_juicer_outputs:
    input:
        marker=JUICER_DONE
    output:
        merged=JUICER_MERGED_NODUPS,
        hic_manifest=JUICER_HIC_MANIFEST
    run:
        import os
        import shutil

        Path(JUICER_RESULTS_DIR).mkdir(parents=True, exist_ok=True)
        merged_source = Path(input.marker).read_text(encoding="utf-8").strip()
        if not merged_source:
            raise ValueError("No merged_nodups path recorded in {}".format(input.marker))
        merged_source_path = Path(merged_source)
        if not merged_source_path.is_file():
            raise FileNotFoundError("merged_nodups file not found: {}".format(merged_source_path))

        merged_output = Path(output.merged)
        if merged_output.exists() or merged_output.is_symlink():
            merged_output.unlink()
        os.symlink(merged_source_path, merged_output)

        hic_files = sorted(Path(JUICER_WORK_DIR).rglob("*.hic"))
        if not hic_files:
            raise FileNotFoundError("No .hic files found under {}".format(JUICER_WORK_DIR))

        with open(output.hic_manifest, "w", encoding="utf-8") as handle:
            handle.write("source\tresult\n")
            for hic_file in hic_files:
                result = Path(JUICER_RESULTS_DIR) / hic_file.name
                if result.exists() or result.is_symlink():
                    result.unlink()
                os.symlink(hic_file, result)
                handle.write("{}\t{}\n".format(hic_file, result))


rule run_3ddna_initial:
    input:
        validation=INPUT_VALIDATION_TSV,
        fasta=SELECTED_FASTA,
        merged=JUICER_MERGED_NODUPS
    output:
        marker=THREEDNA_DONE
    log:
        os.path.join(LOGS_DIR, "02_hic_scaffold", "3ddna.log")
    params:
        work_dir=THREEDNA_WORK_DIR,
        extra=OPTIONS.get("three_dna_extra_args", "")
    threads: THREADS
    shell:
        """
        mkdir -p "{params.work_dir}" "{LOGS_DIR}/02_hic_scaffold"
        cd "{params.work_dir}"
        bash "{TOOLS[run_3ddna]}" -r 0 {params.extra} "{input.fasta}" "{input.merged}" > "{log}" 2>&1
        find . -maxdepth 1 \\( -type f -o -type l \\) \\( -name '*.hic' -o -name '*.assembly' -o -name '*.fa' -o -name '*.fasta' -o -name '*.FINAL*' \\) -size +0c | sort > "{output.marker}.tmp"
        test -s "{output.marker}.tmp"
        mv "{output.marker}.tmp" "{output.marker}"
        """


rule collect_3ddna_outputs:
    input:
        marker=THREEDNA_DONE
    output:
        hic=THREEDNA_REVIEW_HIC,
        assembly=THREEDNA_REVIEW_ASSEMBLY,
        manifest=THREEDNA_MANIFEST
    run:
        import os

        Path(THREEDNA_RESULTS_DIR).mkdir(parents=True, exist_ok=True)
        review_hic_output = Path(output.hic)
        review_assembly_output = Path(output.assembly)
        paths = []
        for line in Path(input.marker).read_text(encoding="utf-8").splitlines():
            path = Path(THREEDNA_WORK_DIR) / line
            if path.is_file():
                paths.append(path)

        # 3D-DNA's same-stem final pair is the initial Juicebox review input.
        prefix = Path(SELECTED_FASTA).stem
        review_hic = Path(THREEDNA_WORK_DIR) / f"{prefix}.final.hic"
        review_assembly = Path(THREEDNA_WORK_DIR) / f"{prefix}.final.assembly"
        for source, result in ((review_hic, review_hic_output), (review_assembly, review_assembly_output)):
            if not source.is_file() or source.stat().st_size == 0:
                raise FileNotFoundError(f"Expected same-stem 3D-DNA review file: {source}")
            if result.exists() or result.is_symlink():
                result.unlink()
            os.symlink(source, result)

        with open(output.manifest, "w", encoding="utf-8") as handle:
            handle.write("kind\tsource\tresult\n")
            handle.write(f"hic\t{review_hic}\t{review_hic_output}\n")
            handle.write(f"assembly\t{review_assembly}\t{review_assembly_output}\n")
            for path in paths:
                if path in (review_hic, review_assembly):
                    continue
                result = Path(THREEDNA_RESULTS_DIR) / path.name
                if result.exists() or result.is_symlink():
                    result.unlink()
                os.symlink(path, result)
                handle.write("extra\t{}\t{}\n".format(path, result))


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
            handle.write("# Hi-C Scaffolding Summary\n\n")
            handle.write("- Juicer merged nodups: `{}`\n".format(input.merged))
            handle.write("- Juicer `.hic` manifest: `{}`\n".format(input.juicer_manifest))
            handle.write("- 3D-DNA review `.hic`: `{}`\n".format(input.review_hic))
            handle.write("- 3D-DNA review `.assembly`: `{}`\n".format(input.review_assembly))
            handle.write("- 3D-DNA manifest: `{}`\n".format(input.three_dna_manifest))
