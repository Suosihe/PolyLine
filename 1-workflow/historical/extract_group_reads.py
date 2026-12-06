#!/usr/bin/env python3
"""Extract long reads from archived scaffold-group read-name lists with seqtk."""

import argparse
import subprocess
import tempfile
from pathlib import Path


def extract(args: argparse.Namespace) -> None:
    target = args.output_dir.resolve()
    if target.exists():
        raise FileExistsError(f"Output directory already exists: {target}")
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".recruited-", dir=target.parent) as temporary:
        stage = Path(temporary) / "reads"
        stage.mkdir()
        for output, reads, names in (
            ("HiFi.fastq", args.hifi, args.hifi_names),
            ("ONT.fastq", args.ont, args.ont_names),
        ):
            result = stage / output
            with result.open("wb") as handle:
                subprocess.run(
                    [args.seqtk, "subseq", str(reads), str(names)], stdout=handle, check=True
                )
            if result.stat().st_size == 0:
                raise ValueError(f"No reads were extracted from {reads} with {names}")
        if target.exists():
            raise FileExistsError(f"Output directory already exists: {target}")
        stage.rename(target)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("hifi", "hifi-names", "ont", "ont-names", "output-dir"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--seqtk", default="seqtk")
    extract(parser.parse_args())


if __name__ == "__main__":
    main()
