#!/usr/bin/env bash
# Align and quality-control the H3K27ac ChIP-seq libraries with nf-core/chipseq
# (protocol steps 1-4). Run from the project folder with Histrader active.

mkdir -p results logs
source resources/project.cfg

# Make the helper scripts of nf-core/chipseq available with -profile conda.
export PATH="$HOME/.nextflow/assets/nf-core/chipseq/bin:$PATH"

# The example has no input/IgG library, so nf-core is used for trimming,
# alignment, filtering, coverage tracks, and MultiQC. Broad peaks and the
# HisTrader input signal are made in steps 13-18 (04_call_h3k27ac_peaks.sh).
time "${CONDA_PREFIX}/bin/nextflow" run nf-core/chipseq -r 2.1.0 \
  -profile conda \
  -c resources/nextflow.config \
  -work-dir work_chip \
  -resume \
  --input resources/samplesheet_chipseq.csv \
  --outdir results/01_nfcore_chipseq \
  --fasta "${GENOME_FA}" \
  --gtf "${GTF}" \
  --blacklist "${BLACKLIST}" \
  --aligner bwa \
  --save_reference true \
  --read_length 150 \
  --narrow_peak false \
  --macs_gsize "${MACS_GSIZE}" \
  --skip_spp true \
  --skip_picard_metrics true \
  --skip_plot_fingerprint true \
  --skip_peak_annotation true \
  --skip_peak_qc true \
  --skip_consensus_peaks true \
  --skip_igv true \
  --save_align_intermeds false

echo "Finished. Inspect results/01_nfcore_chipseq/multiqc/broad_peak/multiqc_report.html"
