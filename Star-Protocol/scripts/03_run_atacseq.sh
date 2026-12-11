#!/usr/bin/env bash
# Align and quality-control the ATAC-seq libraries with nf-core/atacseq
# (protocol steps 5-8). Run from the project folder with Histrader active.

mkdir -p results logs
source resources/project.cfg
export PATH="$HOME/.nextflow/assets/nf-core/atacseq/bin:$PATH"

time "${CONDA_PREFIX}/bin/nextflow" run nf-core/atacseq -r 2.1.2 \
  -profile conda \
  -c resources/nextflow.config \
  -work-dir work_atac \
  -resume \
  --input resources/samplesheet_atac.csv \
  --outdir results/01b_nfcore_atacseq \
  --fasta "${GENOME_FA}" \
  --gtf "${GTF}" \
  --aligner bwa \
  --read_length 150 \
  --narrow_peak true \
  --macs_fdr 0.05 \
  --macs_gsize "${MACS_GSIZE}" \
  --skip_picard_metrics true \
  --skip_consensus_peaks true \
  --mito_name "${MITO_NAME}"

echo "Finished. Inspect the MultiQC report in results/01b_nfcore_atacseq/multiqc/"
echo "Filtered BAM files:"
ls results/01_nfcore_chipseq/bwa/merged_library/*.mLb.clN.sorted.bam \
   results/01b_nfcore_atacseq/bwa/merged_library/*.mLb.clN.sorted.bam
