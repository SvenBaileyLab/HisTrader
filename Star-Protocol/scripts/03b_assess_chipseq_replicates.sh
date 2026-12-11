#!/usr/bin/env bash
# Assess H3K27ac replicate agreement before deciding whether to pool BAMs
# (protocol steps 9-12).

source resources/project.cfg

BAM_DIR=results/01_nfcore_chipseq/bwa/merged_library
OUT_DIR=results/01b_replicate_correlation
mkdir -p "${OUT_DIR}"

for CONDITION in "${TREAT_LABEL}" "${CTRL_LABEL}"; do
  BAMS=("${BAM_DIR}/${ANTIBODY}_${CONDITION}_REP"*.mLb.clN.sorted.bam)

  if [ ! -f "${BAMS[0]}" ]; then
    echo "No BAM files found for ${CONDITION}" >&2
    exit 1
  fi

  LABELS=()
  for BAM in "${BAMS[@]}"; do
    NAME=$(basename "${BAM}" .mLb.clN.sorted.bam)
    LABELS+=("${NAME}")
  done

  echo "Calculating ${CONDITION} replicate correlation from ${#BAMS[@]} BAM files"

  "${CONDA_PREFIX}/bin/multiBamSummary" bins \
    --bamfiles "${BAMS[@]}" \
    --labels "${LABELS[@]}" \
    --binSize 10000 \
    --blackListFileName "${BLACKLIST}" \
    --numberOfProcessors 4 \
    --outFileName "${OUT_DIR}/${CONDITION}.replicate_bins.npz" \
    --outRawCounts "${OUT_DIR}/${CONDITION}.replicate_bin_counts.tsv"

  "${CONDA_PREFIX}/bin/plotCorrelation" \
    --corData "${OUT_DIR}/${CONDITION}.replicate_bins.npz" \
    --corMethod spearman \
    --skipZeros \
    --whatToPlot heatmap \
    --plotNumbers \
    --plotTitle "${CONDITION} replicate correlation" \
    --outFileCorMatrix "${OUT_DIR}/${CONDITION}.spearman_matrix.tsv" \
    --plotFile "${OUT_DIR}/${CONDITION}.spearman_heatmap.png"

  "${CONDA_PREFIX}/bin/plotCorrelation" \
    --corData "${OUT_DIR}/${CONDITION}.replicate_bins.npz" \
    --corMethod pearson \
    --skipZeros \
    --whatToPlot scatterplot \
    --plotTitle "${CONDITION} replicate signal agreement" \
    --outFileCorMatrix "${OUT_DIR}/${CONDITION}.pearson_matrix.tsv" \
    --plotFile "${OUT_DIR}/${CONDITION}.pearson_scatter.png"
done

"${CONDA_PREFIX}/bin/python" scripts/03b_plot_replicate_correlations.py

echo "Correlation results are in results/01b_replicate_correlation/"
echo "Set REPLICATE_MODE=merge or REPLICATE_MODE=keep in resources/project.cfg before steps 13-18."
