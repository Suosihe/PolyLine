#!/usr/bin/env python3
"""Write the manual Juicebox review checkpoint for the v1 workflow."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


def _require_nonempty(path: Path, label: str) -> None:
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"{label} is missing or empty: {path}")


def write_checkpoint(
    *,
    assembly_fasta: str | Path,
    hic_file: str | Path,
    assembly_file: str | Path,
    output_tsv: str | Path,
    output_md: str | Path,
    reviewed_dir: str | Path,
    command: str,
) -> None:
    assembly_fasta = Path(assembly_fasta)
    hic_file = Path(hic_file)
    assembly_file = Path(assembly_file)
    output_tsv = Path(output_tsv)
    output_md = Path(output_md)
    reviewed_dir = Path(reviewed_dir)

    _require_nonempty(assembly_fasta, "assembly FASTA")
    _require_nonempty(hic_file, "Juicebox .hic file")
    _require_nonempty(assembly_file, "3D-DNA .assembly file")

    output_tsv.parent.mkdir(parents=True, exist_ok=True)
    output_md.parent.mkdir(parents=True, exist_ok=True)
    reviewed_dir.mkdir(parents=True, exist_ok=True)

    entries = [
        ("assembly_fasta", str(assembly_fasta)),
        ("juicebox_hic", str(hic_file)),
        ("juicebox_assembly", str(assembly_file)),
        ("reviewed_output_dir", str(reviewed_dir)),
        ("command", command),
    ]

    with output_tsv.open("w", encoding="utf-8") as handle:
        handle.write("key\tvalue\n")
        for key, value in entries:
            handle.write(f"{key}\t{value}\n")

    with output_md.open("w", encoding="utf-8") as handle:
        handle.write("# Juicebox Review Required\n\n")
        handle.write("Open the `.hic` and `.assembly` files in Juicebox for manual curation.\n\n")
        handle.write(f"- assembly FASTA: `{assembly_fasta}`\n")
        handle.write(f"- Juicebox `.hic`: `{hic_file}`\n")
        handle.write(f"- 3D-DNA `.assembly`: `{assembly_file}`\n")
        handle.write(f"- reviewed files directory for v2: `{reviewed_dir}`\n")
        handle.write(f"- checkpoint command: `{command}`\n\n")
        handle.write("After review, place manually curated files in the reviewed files directory before starting v2.\n")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly-fasta", required=True)
    parser.add_argument("--hic-file", required=True)
    parser.add_argument("--assembly-file", required=True)
    parser.add_argument("--output-tsv", required=True)
    parser.add_argument("--output-md", required=True)
    parser.add_argument("--reviewed-dir", required=True)
    parser.add_argument("--command", required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    write_checkpoint(
        assembly_fasta=args.assembly_fasta,
        hic_file=args.hic_file,
        assembly_file=args.assembly_file,
        output_tsv=args.output_tsv,
        output_md=args.output_md,
        reviewed_dir=args.reviewed_dir,
        command=args.command,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
