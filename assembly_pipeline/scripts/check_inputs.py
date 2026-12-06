#!/usr/bin/env python3
"""Validate wasabi assembly pipeline inputs before expensive jobs run."""

from __future__ import annotations

import argparse
import os
import shutil
import sys
from pathlib import Path


def _parse_pair(value: str) -> tuple[str, str]:
    if "=" not in value:
        raise argparse.ArgumentTypeError(f"Expected key=value, got {value!r}")
    key, item = value.split("=", 1)
    key = key.strip()
    item = item.strip()
    if not key or not item:
        raise argparse.ArgumentTypeError(f"Expected non-empty key=value, got {value!r}")
    return key, item


def _tool_available(command: str) -> tuple[bool, str]:
    if not command:
        return False, "empty command"
    command_path = Path(command)
    if command_path.is_absolute() or "/" in command:
        exists = command_path.exists()
        executable = os.access(command_path, os.X_OK)
        if exists and executable:
            return True, str(command_path)
        if exists and command_path.suffix == ".sh" and os.access(command_path, os.R_OK):
            return True, f"readable shell script: {command_path}"
        if exists:
            return False, f"exists but is not executable: {command_path}"
        return False, f"not found: {command_path}"
    resolved = shutil.which(command)
    if resolved:
        return True, resolved
    return False, f"not found on PATH: {command}"


def _append(rows: list[tuple[str, str, str, str]], category: str, name: str, ok: bool, detail: str) -> None:
    rows.append((category, name, "OK" if ok else "FAIL", detail))


def validate(
    *,
    project_root: str | Path,
    reads_dir: str | Path,
    read_files: dict[str, str],
    tools: dict[str, str],
    output_tsv: str | Path,
    output_report: str | Path,
    threads: int,
    sample: str,
    genome_id: str,
) -> int:
    project_root = Path(project_root)
    reads_dir = Path(reads_dir)
    output_tsv = Path(output_tsv)
    output_report = Path(output_report)
    rows: list[tuple[str, str, str, str]] = []

    for directory_name in ("work", "results", "logs", "checkpoints", "reports"):
        directory = project_root / directory_name
        try:
            directory.mkdir(parents=True, exist_ok=True)
            _append(rows, "directory", directory_name, directory.is_dir(), str(directory))
        except OSError as exc:
            _append(rows, "directory", directory_name, False, str(exc))

    _append(rows, "config", "threads", threads > 0, str(threads))
    _append(rows, "config", "sample", bool(sample), sample or "empty")
    _append(rows, "config", "genome_id", bool(genome_id), genome_id or "empty")

    if read_files and any(not Path(name).is_absolute() for name in read_files.values()):
        _append(rows, "directory", "reads_dir", reads_dir.is_dir(), str(reads_dir))
    for role, filename in sorted(read_files.items()):
        read_path = reads_dir / filename
        ok = read_path.is_file() and read_path.stat().st_size > 0 if read_path.exists() else False
        detail = str(read_path) if ok else f"missing or empty: {read_path}"
        _append(rows, "read", role, ok, detail)

    for name, command in sorted(tools.items()):
        ok, detail = _tool_available(command)
        _append(rows, "tool", name, ok, detail)

    output_tsv.parent.mkdir(parents=True, exist_ok=True)
    output_report.parent.mkdir(parents=True, exist_ok=True)
    with output_tsv.open("w", encoding="utf-8") as handle:
        handle.write("category\tname\tstatus\tdetail\n")
        for row in rows:
            handle.write("\t".join(row) + "\n")

    failed = [row for row in rows if row[2] != "OK"]
    with output_report.open("w", encoding="utf-8") as handle:
        handle.write("# Input Validation\n\n")
        handle.write(f"- project_root: `{project_root}`\n")
        handle.write(f"- reads_dir: `{reads_dir}`\n")
        handle.write(f"- sample: `{sample}`\n")
        handle.write(f"- genome_id: `{genome_id}`\n")
        handle.write(f"- threads: `{threads}`\n")
        handle.write(f"- status: `{'FAIL' if failed else 'OK'}`\n\n")
        handle.write("| category | name | status | detail |\n")
        handle.write("|---|---|---|---|\n")
        for category, name, status, detail in rows:
            handle.write(f"| {category} | {name} | {status} | `{detail}` |\n")

    return 1 if failed else 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", required=True)
    parser.add_argument("--reads-dir", required=True)
    parser.add_argument("--read", action="append", type=_parse_pair, default=[])
    parser.add_argument("--tool", action="append", type=_parse_pair, default=[])
    parser.add_argument("--output-tsv", required=True)
    parser.add_argument("--output-report", required=True)
    parser.add_argument("--threads", required=True, type=int)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--genome-id", required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    return validate(
        project_root=args.project_root,
        reads_dir=args.reads_dir,
        read_files=dict(args.read),
        tools=dict(args.tool),
        output_tsv=args.output_tsv,
        output_report=args.output_report,
        threads=args.threads,
        sample=args.sample,
        genome_id=args.genome_id,
    )


if __name__ == "__main__":
    sys.exit(main())
