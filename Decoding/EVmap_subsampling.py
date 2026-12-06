#!/usr/bin/env python3
"""Randomly subsample reads from a gzipped FASTQ file."""

import gzip
import random
import sys


def split_fastq_by_reads(input_file, output_file, target_reads=10000000):
    """Randomly sample approximately target_reads reads from a FASTQ file.

    The input file is scanned twice: first to count reads, then to perform
    Bernoulli sampling. The actual output count may differ slightly from the
    requested target unless all reads are selected.
    """
    if target_reads <= 0:
        raise ValueError("target_reads must be a positive integer")

    print(f"Target: {target_reads:,} reads")

    # First pass: count complete FASTQ records.
    print("Counting reads in the input file...")
    with gzip.open(input_file, "rb") as handle:
        total_records = 0
        lines = []

        for line in handle:
            lines.append(line)
            if len(lines) == 4:
                total_records += 1
                lines = []

        if lines:
            raise ValueError("Truncated FASTQ record at the end of the input file")

    if total_records == 0:
        raise ValueError("The input FASTQ file contains no reads")

    print(f"Input file: {total_records:,} reads")

    sampling_ratio = min(1.0, target_reads / total_records)
    actual_target_reads = min(target_reads, total_records)

    print(
        f"Sampling target: {actual_target_reads:,} reads "
        f"(sampling probability: {sampling_ratio:.2%})"
    )

    # Second pass: select each read with the calculated probability.
    current_reads = 0
    with gzip.open(input_file, "rb") as f_in, gzip.open(output_file, "wb") as f_out:
        lines = []
        processed_records = 0

        for line in f_in:
            lines.append(line)

            if len(lines) == 4:
                processed_records += 1

                if random.random() < sampling_ratio and current_reads < actual_target_reads:
                    f_out.writelines(lines)
                    current_reads += 1

                lines = []

                if processed_records % 10000000 == 0:
                    progress = min(1.0, current_reads / actual_target_reads)
                    print(
                        f"Progress: {processed_records:,}/{total_records:,} records; "
                        f"selected: {current_reads:,} records ({progress:.1%})"
                    )

                if current_reads >= actual_target_reads:
                    break

    print("\nDone!")
    print(f"Reads written: {current_reads:,}")
    print(f"Output file: {output_file}")


def main():
    if len(sys.argv) not in (3, 4):
        print(
            "Usage: python EVmap_subsampling.py "
            "input.fastq.gz output.fastq.gz [target_reads]"
        )
        print("Default target: 10,000,000 reads")
        sys.exit(1)

    input_file = sys.argv[1]
    output_file = sys.argv[2]
    target_reads = int(sys.argv[3]) if len(sys.argv) == 4 else 10000000

    split_fastq_by_reads(input_file, output_file, target_reads)


if __name__ == "__main__":
    main()
