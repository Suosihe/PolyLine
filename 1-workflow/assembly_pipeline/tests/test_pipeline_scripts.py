import csv
import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"


def load_script(name):
    path = SCRIPTS / f"{name}.py"
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


class PipelineScriptTests(unittest.TestCase):
    def test_gfa_to_fasta_writes_only_segment_records_and_wraps_sequences(self):
        gfa_to_fasta = load_script("gfa_to_fasta")
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            gfa = tmp_path / "input.gfa"
            fasta = tmp_path / "output.fa"
            gfa.write_text(
                "H\tVN:Z:1.0\n"
                "S\tutg000001l\tACGTACGT\n"
                "L\tutg000001l\t+\tutg000002l\t-\t0M\n"
                "S\tutg000002l\tNNNNAC\n",
                encoding="utf-8",
            )
            count = gfa_to_fasta.convert_gfa_to_fasta(gfa, fasta, wrap=4)
            self.assertEqual(count, 2)
            self.assertEqual(
                fasta.read_text(encoding="utf-8"),
                ">utg000001l\nACGT\nACGT\n>utg000002l\nNNNN\nAC\n",
            )

    def test_fasta_stats_reports_lengths_n_stats_and_gaps(self):
        fasta_stats = load_script("fasta_stats")
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "assembly.fa"
            stats = Path(tmp) / "stats.tsv"
            fasta.write_text(
                ">ctg1\nAAAAANNNNAAAAA\n"
                ">ctg2\nCCCCCCCCCC\n"
                ">ctg3\nGGGG\n",
                encoding="utf-8",
            )
            result = fasta_stats.compute_fasta_stats(fasta)
            fasta_stats.write_stats(result, stats)
            self.assertEqual(result["sequence_count"], 3)
            self.assertEqual(result["total_length"], 28)
            self.assertEqual(result["largest_sequence"], 14)
            self.assertEqual(result["n50"], 14)
            self.assertEqual(result["n_count"], 4)
            self.assertEqual(result["gap_count"], 1)
            with stats.open(encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(rows[0]["metric"], "sequence_count")
            self.assertEqual(rows[0]["value"], "3")

    def test_check_inputs_fails_for_missing_reads_and_records_available_tools(self):
        check_inputs = load_script("check_inputs")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            reads = root / "reads"
            reads.mkdir()
            existing = reads / "eu.hifi0517.fastq"
            existing.write_text("@r\nAC\n+\nII\n", encoding="utf-8")
            output = root / "validation.tsv"
            report = root / "validation.md"
            status = check_inputs.validate(
                project_root=root,
                reads_dir=reads,
                read_files={
                    "hifi": "eu.hifi0517.fastq",
                    "ont_ul": "missing.fq.gz",
                },
                tools={"python": sys.executable},
                output_tsv=output,
                output_report=report,
                threads=40,
                sample="euulhl0",
                genome_id="ulhl0",
            )
            self.assertEqual(status, 1)
            text = output.read_text(encoding="utf-8")
            self.assertIn("read\tont_ul\tFAIL", text)
            self.assertIn("tool\tpython\tOK", text)

    def test_check_inputs_accepts_readable_shell_script_tools(self):
        check_inputs = load_script("check_inputs")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            reads = root / "reads"
            reads.mkdir()
            read = reads / "read.fq"
            script = root / "run-asm-pipeline.sh"
            read.write_text("@r\nAC\n+\nII\n", encoding="utf-8")
            script.write_text("#!/bin/bash\necho ok\n", encoding="utf-8")
            script.chmod(0o644)
            output = root / "validation.tsv"
            report = root / "validation.md"
            status = check_inputs.validate(
                project_root=root,
                reads_dir=reads,
                read_files={"hifi": "read.fq"},
                tools={"run_3ddna": str(script)},
                output_tsv=output,
                output_report=report,
                threads=1,
                sample="euulhl0",
                genome_id="ulhl0",
            )
            self.assertEqual(status, 0)
            self.assertIn("tool\trun_3ddna\tOK", output.read_text(encoding="utf-8"))

    def test_checkpoint_writer_requires_review_files_and_writes_markdown(self):
        checkpoint = load_script("write_juicebox_checkpoint")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "assembly.fa"
            hic = root / "review.hic"
            assembly = root / "review.assembly"
            fasta.write_text(">a\nAC\n", encoding="utf-8")
            hic.write_text("hic", encoding="utf-8")
            assembly.write_text("assembly", encoding="utf-8")
            out_tsv = root / "checkpoint.tsv"
            out_md = root / "checkpoint.md"
            checkpoint.write_checkpoint(
                assembly_fasta=fasta,
                hic_file=hic,
                assembly_file=assembly,
                output_tsv=out_tsv,
                output_md=out_md,
                reviewed_dir=root / "reviewed",
                command="snakemake --cores 40",
            )
            self.assertIn("juicebox_hic", out_tsv.read_text(encoding="utf-8"))
            md = out_md.read_text(encoding="utf-8")
            self.assertIn("Juicebox Review Required", md)
            self.assertIn(str(hic), md)

    def test_hcgs_detects_collapsed_and_chimeric_windows(self):
        hcgs = load_script("hcgs_segment")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            lengths = root / "assembly.fai"
            busco = root / "full_table.tsv"
            contacts = root / "contacts.tsv"
            hifi_depth = root / "hifi_depth.tsv"
            ont_depth = root / "ont_depth.tsv"
            output_dir = root / "hcgs"

            lengths.write_text(
                "ctgA\t3000\n"
                "ctgB\t1000\n"
                "ctgC\t1000\n",
                encoding="utf-8",
            )
            busco.write_text(
                "# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\n"
                "BUSCO1\tComplete\tctgA\t100\t200\t+\n"
                "BUSCO1\tComplete\tctgB\t100\t200\t+\n"
                "BUSCO2\tComplete\tctgA\t1200\t1300\t+\n"
                "BUSCO2\tComplete\tctgB\t500\t600\t+\n",
                encoding="utf-8",
            )
            contacts.write_text(
                "chrom1\tpos1\tchrom2\tpos2\tcount\n"
                "ctgA\t100\tctgB\t100\t80\n"
                "ctgA\t1200\tctgB\t500\t70\n"
                "ctgA\t2200\tctgC\t100\t90\n",
                encoding="utf-8",
            )
            hifi_depth.write_text(
                "ctgA\t0\t1000\t200\n"
                "ctgA\t1000\t2000\t210\n"
                "ctgA\t2000\t3000\t100\n"
                "ctgB\t0\t1000\t100\n"
                "ctgC\t0\t1000\t100\n",
                encoding="utf-8",
            )
            ont_depth.write_text(
                "ctgA\t0\t1000\t190\n"
                "ctgA\t1000\t2000\t205\n"
                "ctgA\t2000\t3000\t100\n"
                "ctgB\t0\t1000\t100\n"
                "ctgB\t1000\t2000\t100\n"
                "ctgC\t0\t1000\t100\n",
                encoding="utf-8",
            )

            hcgs.run_hcgs(
                sequence_lengths=lengths,
                busco_full_table=busco,
                contacts=contacts,
                output_dir=output_dir,
                window_size=1000,
                hifi_depth=hifi_depth,
                ont_depth=ont_depth,
                min_contacts=10,
                top_n_edges_per_window=2,
                depth_high_ratio=1.5,
            )

            anchors = output_dir / "01_busco_anchors.tsv"
            matrix = output_dir / "03_window_signal_matrix.tsv"
            report = output_dir / "05_candidate_intervals.report.tsv"
            self.assertIn("BUSCO1", anchors.read_text(encoding="utf-8"))
            matrix_text = matrix.read_text(encoding="utf-8")
            self.assertIn("hic_cluster", matrix_text)
            self.assertIn("hifi_depth_ratio", matrix_text)
            report_text = report.read_text(encoding="utf-8")
            self.assertIn("collapsed_homeolog", report_text)
            self.assertIn("chimera_switch", report_text)

    def test_hcgs_reads_space_separated_juicer_merged_nodups_contacts(self):
        hcgs = load_script("hcgs_segment")
        lengths = {"ptg000001l": 2000, "ptg000002l": 2000}
        windows, windows_by_contig = hcgs.build_windows(lengths, 1000)
        with tempfile.TemporaryDirectory() as tmp:
            contacts = Path(tmp) / "merged_nodups.txt"
            contacts.write_text(
                "0 ptg000001l 100 0 16 ptg000002l 200 0 8 150M A 0 150M T read1 read1\n"
                "0 ptg000001l 1100 0 16 ptg000002l 1200 0 8 150M A 0 150M T read2 read2\n",
                encoding="utf-8",
            )
            edges = hcgs.read_contacts(contacts, windows_by_contig)
            self.assertEqual(edges[("ptg000001l:0-1000", "ptg000002l:0-1000")], 1.0)
            self.assertEqual(edges[("ptg000001l:1000-2000", "ptg000002l:1000-2000")], 1.0)

    def test_hcgs_reads_high_conf_miniprot_anchor_table(self):
        hcgs = load_script("hcgs_segment")
        lengths = {"ctgA": 2000, "ctgB": 2000}
        windows, windows_by_contig = hcgs.build_windows(lengths, 1000)
        window_by_id = {window.window_id: window for window in windows}
        with tempfile.TemporaryDirectory() as tmp:
            anchors = Path(tmp) / "high_conf_busco_anchors.tsv"
            anchors.write_text(
                "busco_id\tcontig\tstart\tend\tstrand\tscore\tquery_coverage\tidentity\tmapq\tquery_id\tcopy_count\n"
                "BUSCO1\tctgA\t101\t200\t+\t500\t0.9\t0.9\t0\tBUSCO1_0\t2\n"
                "BUSCO1\tctgB\t1101\t1200\t+\t500\t0.9\t0.9\t0\tBUSCO1_1\t2\n",
                encoding="utf-8",
            )
            rows = hcgs.read_busco_anchors(anchors, windows_by_contig, window_by_id)
            self.assertEqual(len(rows), 2)
            self.assertEqual(rows[0]["status"], "Duplicated")
            self.assertEqual(rows[0]["window_id"], "ctgA:0-1000")
            self.assertIn("ctgB:1000-2000", window_by_id["ctgA:0-1000"].homolog_windows)

    def test_hcgs_reads_float_window_depth_values(self):
        hcgs = load_script("hcgs_segment")
        lengths = {"ctgA": 2000}
        _windows, windows_by_contig = hcgs.build_windows(lengths, 1000)
        with tempfile.TemporaryDirectory() as tmp:
            depth = Path(tmp) / "depth.tsv"
            depth.write_text(
                "ctgA\t0\t1000\t1.5\n"
                "ctgA\t1000\t2000\t0.5\n",
                encoding="utf-8",
            )
            values = hcgs.read_depth_table(depth, windows_by_contig, "hifi")
            self.assertAlmostEqual(values["ctgA:0-1000"]["hifi_depth_count"], 1.5)
            self.assertAlmostEqual(values["ctgA:0-1000"]["hifi_depth_ratio"], 1.5)
            self.assertAlmostEqual(values["ctgA:1000-2000"]["hifi_depth_ratio"], 0.5)

    def test_hcgs_does_not_call_cluster_switch_for_uninformative_singleton_windows(self):
        hcgs = load_script("hcgs_segment")
        lengths = {"ctgA": 3000}
        windows, _windows_by_contig = hcgs.build_windows(lengths, 1000)
        window_by_id = {window.window_id: window for window in windows}
        for index, window in enumerate(windows, start=1):
            window.hic_cluster = f"HIC{index:04d}"

        hcgs.assign_states(windows, window_by_id)

        self.assertFalse(any(window.cluster_switch for window in windows))
        self.assertTrue(all(window.state == "uncertain" for window in windows))

    def test_hcgs_integrates_refined_homology_clusters_with_hic_and_depth(self):
        hcgs = load_script("hcgs_segment")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            lengths = root / "assembly.fai"
            busco = root / "full_table.tsv"
            contacts = root / "contacts.tsv"
            hifi_depth = root / "hifi_depth.tsv"
            homology_clusters = root / "refined_homeolog_contig_clusters.tsv"
            homology_contigs = root / "contig_homology_summary.tsv"
            output_dir = root / "hcgs"

            lengths.write_text(
                "ctgA\t3000\n"
                "ctgB\t1000\n"
                "ctgC\t1000\n",
                encoding="utf-8",
            )
            busco.write_text(
                "# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\n"
                "BUSCO1\tComplete\tctgA\t100\t200\t+\n"
                "BUSCO1\tComplete\tctgB\t100\t200\t+\n"
                "BUSCO2\tComplete\tctgA\t1200\t1300\t+\n"
                "BUSCO2\tComplete\tctgB\t500\t600\t+\n",
                encoding="utf-8",
            )
            contacts.write_text(
                "chrom1\tpos1\tchrom2\tpos2\tcount\n"
                "ctgA\t100\tctgB\t100\t80\n"
                "ctgA\t1200\tctgB\t500\t70\n"
                "ctgA\t2200\tctgC\t100\t90\n",
                encoding="utf-8",
            )
            hifi_depth.write_text(
                "ctgA\t0\t1000\t200\n"
                "ctgA\t1000\t2000\t210\n"
                "ctgA\t2000\t3000\t100\n"
                "ctgB\t0\t1000\t100\n"
                "ctgC\t0\t1000\t100\n",
                encoding="utf-8",
            )
            homology_clusters.write_text(
                "cluster_id\tcontig_count\tcontigs\tedge_count\ttotal_shared_buscos\tmax_pair_shared_buscos\n"
                "HC0001\t2\tctgA,ctgB\t1\t2\t2\n",
                encoding="utf-8",
            )
            homology_contigs.write_text(
                "contig\tlength\tanchor_count\tunique_busco_count\tfull_degree\tbest_full_partner\tbest_full_shared_buscos\tfull_cluster_id\trefined_degree\tbest_refined_partner\tbest_refined_shared_buscos\trefined_cluster_id\tfull_neighbors\trefined_neighbors\n"
                "ctgA\t3000\t2\t2\t1\tctgB\t2\tHC0001\t1\tctgB\t2\tHC0001\tctgB:2\tctgB:2\n"
                "ctgB\t1000\t2\t2\t1\tctgA\t2\tHC0001\t1\tctgA\t2\tHC0001\tctgA:2\tctgA:2\n",
                encoding="utf-8",
            )

            summary = hcgs.run_hcgs(
                sequence_lengths=lengths,
                busco_full_table=busco,
                contacts=contacts,
                output_dir=output_dir,
                window_size=1000,
                hifi_depth=hifi_depth,
                min_contacts=10,
                top_n_edges_per_window=2,
                depth_high_ratio=1.5,
                homology_clusters=homology_clusters,
                homology_contigs=homology_contigs,
            )

            self.assertEqual(summary["homology_clusters"], 1)
            cluster_matrix = (output_dir / "06_homology_cluster_signal_matrix.tsv").read_text(encoding="utf-8")
            self.assertIn("HC0001\t2\tctgA,ctgB", cluster_matrix)
            self.assertIn("collapsed_homeolog", cluster_matrix)
            self.assertIn("collapse_signal=2", cluster_matrix)
            self.assertIn("chimera_signal=1", cluster_matrix)
            contig_matrix = (output_dir / "08_homology_contig_signal_matrix.tsv").read_text(encoding="utf-8")
            self.assertIn("ctgA\tHC0001\t3000\t3\t2", contig_matrix)
            candidates = (output_dir / "07_homology_cluster_candidates.tsv").read_text(encoding="utf-8")
            self.assertIn("HC0001\tcollapsed_homeolog", candidates)

    def test_miniprot_paf_to_busco_table_groups_reference_variants(self):
        converter = load_script("miniprot_paf_to_busco_table")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            paf = root / "busco_miniprot.paf"
            out = root / "full_table.tsv"
            paf.write_text(
                "10007at3699_0\t300\t0\t280\t+\tptg000001l\t5000\t100\t1200\t250\t280\t60\tAS:i:500\n"
                "10007at3699_1\t300\t0\t270\t-\tptg000002l\t5000\t2000\t3200\t240\t270\t60\tAS:i:480\n"
                "20000at3699\t100\t0\t20\t+\tptg000003l\t5000\t100\t200\t10\t20\t1\tAS:i:20\n",
                encoding="utf-8",
            )
            rows = converter.convert_paf_to_busco_table(
                paf_path=paf,
                output_path=out,
                min_query_coverage=0.5,
                min_mapq=10,
            )
            self.assertEqual(len(rows), 2)
            self.assertEqual(rows[0]["busco_id"], "10007at3699")
            self.assertEqual(rows[0]["status"], "Duplicated")
            self.assertEqual(rows[0]["contig"], "ptg000001l")
            self.assertEqual(rows[0]["start"], "101")
            self.assertEqual(rows[0]["end"], "1200")
            text = out.read_text(encoding="utf-8")
            self.assertIn("10007at3699\tDuplicated\tptg000002l\t2001\t3200", text)
            self.assertNotIn("20000at3699", text)

    def test_build_miniprot_homology_deduplicates_pairs_and_clusters_contigs(self):
        homology = load_script("build_miniprot_homology")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            paf = root / "miniprot.paf"
            out = root / "homology"
            paf.write_text(
                "BUSCO1_0\t300\t0\t280\t+\tptgA\t5000\t100\t1200\t250\t280\t0\tAS:i:500\n"
                "BUSCO1_1\t300\t0\t280\t+\tptgA\t5000\t120\t1220\t250\t280\t0\tAS:i:450\n"
                "BUSCO1_2\t300\t0\t280\t+\tptgB\t5000\t2000\t3200\t250\t280\t0\tAS:i:520\n"
                "BUSCO2_0\t200\t0\t180\t+\tptgA\t5000\t2000\t2800\t180\t180\t0\tAS:i:300\n"
                "BUSCO2_1\t200\t0\t180\t+\tptgB\t5000\t3300\t3900\t180\t180\t0\tAS:i:310\n"
                "BUSCO3_0\t200\t0\t100\t+\tptgC\t5000\t100\t700\t100\t100\t0\tAS:i:100\n",
                encoding="utf-8",
            )
            summary = homology.build_homology(
                paf_path=paf,
                output_dir=out,
                min_query_coverage=0.7,
                max_copies_per_busco=8,
                min_pair_shared_buscos=1,
                cluster_min_shared_buscos=2,
            )

            self.assertEqual(summary["raw_hits"], 6)
            self.assertEqual(summary["deduplicated_hits"], 4)
            self.assertEqual(summary["high_confidence_hits"], 4)
            anchors = (out / "high_conf_busco_anchors.tsv").read_text(encoding="utf-8")
            self.assertIn("BUSCO1\tptgA\t101\t1200", anchors)
            self.assertNotIn("BUSCO1\tptgA\t121\t1220", anchors)
            pairs = (out / "contig_pair_homology.tsv").read_text(encoding="utf-8")
            self.assertIn("ptgA\tptgB\t2\tBUSCO1,BUSCO2\thigh", pairs)
            clusters = (out / "homeolog_contig_clusters.tsv").read_text(encoding="utf-8")
            self.assertIn("HC0001\t2\tptgA,ptgB", clusters)

    def test_build_miniprot_homology_refined_graph_removes_weak_bridges(self):
        homology = load_script("build_miniprot_homology")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            paf = root / "miniprot.paf"
            out = root / "homology"
            lines = []

            def add_pair(busco_prefix, count, contig_a, contig_b):
                for index in range(1, count + 1):
                    busco_id = f"{busco_prefix}{index:02d}"
                    start_a = 1000 + index * 1000
                    start_b = 2000 + index * 1000
                    lines.append(
                        f"{busco_id}_0\t300\t0\t280\t+\t{contig_a}\t200000\t{start_a}\t{start_a + 900}\t260\t280\t0\tAS:i:500\n"
                    )
                    lines.append(
                        f"{busco_id}_1\t300\t0\t280\t+\t{contig_b}\t200000\t{start_b}\t{start_b + 900}\t260\t280\t0\tAS:i:500\n"
                    )

            add_pair("AB", 10, "ptgA", "ptgB")
            add_pair("BC", 4, "ptgB", "ptgC")
            add_pair("CD", 9, "ptgC", "ptgD")
            paf.write_text("".join(lines), encoding="utf-8")

            summary = homology.build_homology(
                paf_path=paf,
                output_dir=out,
                min_query_coverage=0.7,
                max_copies_per_busco=4,
                min_pair_shared_buscos=1,
                cluster_min_shared_buscos=1,
                refined_top_n=2,
                refined_min_best_ratio=0.5,
            )

            self.assertEqual(summary["contig_pair_count"], 3)
            self.assertEqual(summary["cluster_count"], 1)
            self.assertEqual(summary["refined_pair_count"], 2)
            self.assertEqual(summary["refined_cluster_count"], 2)
            refined_pairs = (out / "refined_contig_pair_homology.tsv").read_text(encoding="utf-8")
            self.assertIn("ptgA\tptgB\t10\t", refined_pairs)
            self.assertIn("ptgC\tptgD\t9\t", refined_pairs)
            self.assertNotIn("ptgB\tptgC\t4\t", refined_pairs)
            refined_clusters = (out / "refined_homeolog_contig_clusters.tsv").read_text(encoding="utf-8")
            self.assertIn("HC0001\t2\tptgA,ptgB", refined_clusters)
            self.assertIn("HC0002\t2\tptgC,ptgD", refined_clusters)
            audit = (out / "pair_filter_audit.tsv").read_text(encoding="utf-8")
            self.assertIn("ptgB\tptgC\t4\t", audit)
            self.assertIn("below_best_ratio", audit)
            buscos = (out / "busco_copy_summary.tsv").read_text(encoding="utf-8")
            self.assertIn("AB01\t2\t2\t2\tno\tptgA,ptgB", buscos)
            contigs = (out / "contig_homology_summary.tsv").read_text(encoding="utf-8")
            self.assertIn("ptgB\t200000\t14\t14\t2\tptgA\t10\tHC0001\t1\tptgA\t10\tHC0001", contigs)
            diagnostics = (out / "cluster_diagnostics.tsv").read_text(encoding="utf-8")
            self.assertIn("refined\tHC0001\t2\t400000\t1\t1.0000\t10\t10\t10.0000\tptgA,ptgB", diagnostics)
            parameters = (out / "parameters.json").read_text(encoding="utf-8")
            self.assertIn('"refined_top_n": 2', parameters)

    def test_paf_window_depth_sums_alignment_overlap_per_window(self):
        depth = load_script("paf_window_depth")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            lengths = root / "assembly.fai"
            paf = root / "reads.paf"
            out = root / "window_depth.tsv"
            lengths.write_text("ctgA\t2000\n", encoding="utf-8")
            paf.write_text(
                "read1\t1000\t0\t1000\t+\tctgA\t2000\t0\t1000\t900\t1000\t60\ttp:A:P\n"
                "read2\t1000\t0\t1000\t+\tctgA\t2000\t500\t1500\t900\t1000\t60\ttp:A:P\n"
                "read3\t1000\t0\t1000\t+\tctgA\t2000\t0\t1000\t900\t1000\t60\ttp:A:S\n",
                encoding="utf-8",
            )
            rows = depth.compute_window_depth(
                paf_path=paf,
                sequence_lengths=lengths,
                output_path=out,
                window_size=1000,
                primary_only=True,
            )

            self.assertEqual(rows[0]["depth"], "1.500000")
            self.assertEqual(rows[1]["depth"], "0.500000")
            self.assertNotIn("read3", out.read_text(encoding="utf-8"))

    def test_diagnose_redundancy_summarizes_copy_number_and_cluster_evidence(self):
        diagnose = load_script("diagnose_redundancy")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            lengths = root / "assembly.fai"
            anchors = root / "high_conf_busco_anchors.tsv"
            full_clusters = root / "homeolog_contig_clusters.tsv"
            refined_clusters = root / "refined_homeolog_contig_clusters.tsv"
            out = root / "diagnosis"

            lengths.write_text(
                "ctgA\t1000\n"
                "ctgB\t1000\n"
                "ctgC\t1000\n"
                "small\t500\n",
                encoding="utf-8",
            )
            anchors.write_text(
                "busco_id\tcontig\tstart\tend\tstrand\tscore\tquery_coverage\tidentity\tmapq\tquery_id\tcopy_count\n"
                "BUSCO1\tctgA\t1\t100\t+\t500\t0.9\t0.9\t0\tBUSCO1_0\t4\n"
                "BUSCO1\tctgB\t1\t100\t+\t500\t0.9\t0.9\t0\tBUSCO1_1\t4\n"
                "BUSCO1\tctgC\t1\t100\t+\t500\t0.9\t0.9\t0\tBUSCO1_2\t4\n"
                "BUSCO1\tsmall\t1\t100\t+\t500\t0.9\t0.9\t0\tBUSCO1_3\t4\n"
                "BUSCO2\tctgA\t200\t300\t+\t500\t0.9\t0.9\t0\tBUSCO2_0\t2\n"
                "BUSCO2\tctgB\t200\t300\t+\t500\t0.9\t0.9\t0\tBUSCO2_1\t2\n",
                encoding="utf-8",
            )
            full_clusters.write_text(
                "cluster_id\tcontig_count\tcontigs\tedge_count\ttotal_shared_buscos\tmax_pair_shared_buscos\n"
                "HC0001\t4\tctgA,ctgB,ctgC,small\t6\t10\t4\n",
                encoding="utf-8",
            )
            refined_clusters.write_text(
                "cluster_id\tcontig_count\tcontigs\tedge_count\ttotal_shared_buscos\tmax_pair_shared_buscos\n"
                "HC0001\t2\tctgA,ctgB\t1\t2\t2\n",
                encoding="utf-8",
            )

            summary = diagnose.run_diagnosis(
                sequence_lengths=lengths,
                busco_anchors=anchors,
                output_dir=out,
                full_clusters=full_clusters,
                refined_clusters=refined_clusters,
                small_contig_threshold=1000,
            )

            self.assertEqual(summary["total_length"], 3500)
            self.assertEqual(summary["busco_copy_4_count"], 1)
            self.assertEqual(summary["full_cluster_count"], 1)
            self.assertEqual(summary["refined_cluster_count"], 1)
            text = (out / "redundancy_diagnosis.tsv").read_text(encoding="utf-8")
            self.assertIn("depth_status\tmissing", text)
            self.assertIn("interpretation\tmulti_copy_busco_signal_present_depth_needed_to_separate_homeolog_vs_haplotype", text)


if __name__ == "__main__":
    unittest.main()
