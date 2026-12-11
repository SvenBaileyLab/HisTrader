#!/usr/bin/env python3
"""Summarize HisTrader output for one sample."""

import argparse
import csv
import subprocess
from pathlib import Path


def intervals(path):
    with path.open() as handle:
        for line in handle:
            fields = line.split("\t")
            yield int(fields[1]), int(fields[2])


def interval_summary(path):
    widths = [end - start for start, end in intervals(path)]
    mean_width = round(sum(widths) / len(widths)) if widths else 0
    return len(widths), mean_width


def peaks_with_multiple_nfrs(peaks, nfrs):
    command = ["bedtools", "intersect", "-c", "-a", str(peaks), "-b", str(nfrs)]
    output = subprocess.check_output(command, text=True)
    return sum(int(line.rstrip().split("\t")[-1]) > 1 for line in output.splitlines())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--peaks", type=Path, required=True)
    parser.add_argument("--nfrs", type=Path, required=True)
    parser.add_argument("--missing", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    n_peaks, mean_peak_bp = interval_summary(args.peaks)
    n_nfr, mean_nfr_bp = interval_summary(args.nfrs)
    multiple = peaks_with_multiple_nfrs(args.peaks, args.nfrs)
    missing = sum(1 for _ in args.missing.open()) if args.missing.exists() else 0

    rows = [
        ("n_peaks", n_peaks, "-"),
        ("mean_peak_bp", mean_peak_bp, 1245),
        ("n_NFR", n_nfr, "-"),
        ("mean_NFR_bp", mean_nfr_bp, 212),
        ("frac_peaks_multiNFR", round(multiple / n_peaks, 3), 0.670),
        ("peaks_no_NFR", missing, "-"),
    ]

    with args.output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value", "paper_A549"])
        writer.writerows(rows)

    for row in rows:
        print("\t".join(map(str, row)))


if __name__ == "__main__":
    main()
