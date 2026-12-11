#!/usr/bin/env python3
"""Optional: peak count, mean width, mapped reads, and FRiP for one sample.

Example (after steps 13-18, REPLICATE_MODE=merge):
  python scripts/optional/04_peak_qc.py --sample H3K27ac_DHT \
    --peaks results/02_macs2/H3K27ac_DHT.condition.peaks.bed \
    --bam results/01_nfcore_chipseq/bwa/condition_merged/H3K27ac_DHT.merged.bam \
    --output results/02_macs2/H3K27ac_DHT.peak_qc.csv
"""

import argparse
import csv
import subprocess
from pathlib import Path


def count_lines(path):
    with path.open() as handle:
        return sum(1 for _ in handle)


def mean_peak_width(path):
    widths = []
    with path.open() as handle:
        for line in handle:
            fields = line.split("\t")
            widths.append(int(fields[2]) - int(fields[1]))
    return round(sum(widths) / len(widths)) if widths else 0


def samtools_count(arguments):
    command = ["samtools", "view", "-c", "-F", "260", *arguments]
    return int(subprocess.check_output(command, text=True).strip())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", required=True)
    parser.add_argument("--peaks", type=Path, required=True)
    parser.add_argument("--bam", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    total_reads = samtools_count([str(args.bam)])
    peak_reads = samtools_count(["-L", str(args.peaks), str(args.bam)])

    row = {
        "sample": args.sample,
        "n_peaks": count_lines(args.peaks),
        "mean_peak_bp": mean_peak_width(args.peaks),
        "mapped_reads": total_reads,
        "reads_in_peaks": peak_reads,
        "frip": round(peak_reads / total_reads, 4) if total_reads else 0,
    }

    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=row)
        writer.writeheader()
        writer.writerow(row)

    print(row)


if __name__ == "__main__":
    main()
