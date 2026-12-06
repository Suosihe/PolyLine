# Final assembly gaps and repeat-associated candidate regions

The input is the 28-pseudomolecule Ejap0415 FASTA indexed by `assembly_history/reference/Ejap0415.fai`. The `Ejap0415.cent.bed` file contains one curated repeat-associated candidate interval per pseudomolecule. Coordinates are 0-based and half-open.

Run `python3 reference_qc/assembly_gap_qc.py --help` for the inputs and output paths. The study run checked all 28 FASTA lengths against the index, streamed the complete assembly and counted literal N/n runs. Its output records 82,707 N bases in 48 runs. The same program computed the overlap with the candidate intervals.

The archived TeloExplorer outputs refer to the historical Ejap1222 sequences. The plant scan with minimum repeat count 30 reported terminal repeat motifs at both ends of 25 copies. The separate threshold-10 scan reported both ends on all 28 copies.
