#!/usr/bin/env python3
"""Prepare Circos tracks from GenBank and render a circular genome plot."""

import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

from Bio import SeqIO


def positive_int(value):
    number = int(value)
    if number <= 0:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return number


def read_bed(path, records):
    sequences = {}
    for index, record in enumerate(records, 1):
        if record.id in sequences:
            raise ValueError(f"duplicate GenBank record ID: {record.id}")
        sequences[record.id] = (f"seq{index}", len(record.seq))

    intervals = []
    with path.open() as bed:
        for line_number, line in enumerate(bed, 1):
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 3:
                raise ValueError(f"{path}:{line_number}: expected at least three tab-separated BED columns")
            name, start_text, end_text = fields[:3]
            if name not in sequences:
                raise ValueError(f"{path}:{line_number}: unknown sequence {name!r}")
            try:
                start, end = int(start_text), int(end_text)
            except ValueError:
                raise ValueError(f"{path}:{line_number}: BED coordinates must be integers")
            chrom, length = sequences[name]
            if not 0 <= start < end <= length:
                raise ValueError(f"{path}:{line_number}: invalid interval {start}-{end} for {name} (length {length})")
            intervals.append((chrom, start, end))
    return intervals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("genbank", type=Path, help="Annotated GenBank file")
    parser.add_argument("-o", "--output-dir", type=Path, required=True,
                        help="Directory for generated tracks and images")
    parser.add_argument("-c", "--config", type=Path,
                        default=Path(__file__).resolve().parent.parent / "config" / "circos.conf",
                        help="Circos configuration file")
    parser.add_argument("--window-size", type=positive_int, default=1000,
                        help="Non-overlapping GC window size in bp (default: 1000)")
    parser.add_argument("--bed", type=Path,
                        help="Optional BED file with regions to highlight")
    args = parser.parse_args()

    circos = shutil.which("circos")
    if not circos:
        parser.error("circos not found in PATH; activate the Circos environment first")

    try:
        records = list(SeqIO.parse(args.genbank, "genbank"))
        if not records:
            raise ValueError("no GenBank records found")
        for record in records:
            if not len(record.seq):
                raise ValueError(f"record {record.id} has an empty sequence")
            # Access the sequence before creating output files, to catch undefined sequences.
            str(record.seq)

        intervals = read_bed(args.bed, records) if args.bed else []
        args.output_dir.mkdir(parents=True, exist_ok=True)
        output = args.output_dir.resolve()
        with (output / "karyotype.txt").open("w") as karyotype, \
             (output / "genes_forward.txt").open("w") as forward, \
             (output / "genes_reverse.txt").open("w") as reverse, \
             (output / "gc_content.txt").open("w") as gc, \
             (output / "regions.txt").open("w") as regions:
            for chrom, start, end in intervals:
                regions.write(f"{chrom} {start} {end}\n")
            for index, record in enumerate(records, 1):
                chrom = f"seq{index}"
                label = re.sub(r"[^A-Za-z0-9_.-]", "_", record.id)
                karyotype.write(f"chr - {chrom} {label} 0 {len(record.seq)} black\n")
                for feature in record.features:
                    if feature.type != "CDS" or feature.location is None:
                        continue
                    for part in feature.location.parts:
                        target = forward if part.strand == 1 else reverse if part.strand == -1 else None
                        if target is not None:
                            target.write(f"{chrom} {int(part.start)} {int(part.end)}\n")
                sequence = str(record.seq).upper()
                for start in range(0, len(sequence), args.window_size):
                    window = sequence[start:start + args.window_size]
                    called = sum(window.count(base) for base in "ACGT")
                    if called:
                        percent = 100 * (window.count("G") + window.count("C")) / called
                        end = start + len(window)
                        gc.write(f"{chrom} {start} {end} {percent:.3f}\n")

        config = args.config.expanduser().resolve()
        if not config.is_file():
            raise ValueError(f"Circos config file not found: {config}")
        subprocess.run([circos, "-conf", str(config)], cwd=output, check=True)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1

    print(f"Plots and tracks written to {output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
