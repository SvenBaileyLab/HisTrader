#!/usr/bin/env bash
# Classify regions as gained, lost, or shared using PEAK_COMPARISON_METHOD in
# project.cfg: intersect (genomic overlap) or diffbind (protocol steps 26-30).

source resources/project.cfg

PEAK_DIR=results/02_macs2
OUT_DIR=results/04_simple_h3k27ac_change
mkdir -p "${OUT_DIR}"

TREAT_PEAKS="${PEAK_DIR}/${ANTIBODY}_${TREAT_LABEL}.condition.peaks.bed"
CTRL_PEAKS="${PEAK_DIR}/${ANTIBODY}_${CTRL_LABEL}.condition.peaks.bed"

if [ ! -s "${TREAT_PEAKS}" ] || [ ! -s "${CTRL_PEAKS}" ]; then
  echo "Condition-level peak files are missing; complete steps 13-18 first" >&2
  exit 1
fi

if [ "${PEAK_COMPARISON_METHOD}" = "intersect" ]; then
  echo "Option A (PEAK_COMPARISON_METHOD=intersect): classify peaks by genomic overlap"

  cp "${TREAT_PEAKS}" "${OUT_DIR}/${TREAT_LABEL}.condition_peaks.bed"
  cp "${CTRL_PEAKS}" "${OUT_DIR}/${CTRL_LABEL}.condition_peaks.bed"

  # Gained: a treatment peak with no overlap in the control condition.
  "${CONDA_PREFIX}/bin/bedtools" intersect -v \
    -a "${TREAT_PEAKS}" -b "${CTRL_PEAKS}" \
    > "${OUT_DIR}/gained_peaks.bed"

  # Lost: a control peak with no overlap in the treatment condition.
  "${CONDA_PREFIX}/bin/bedtools" intersect -v \
    -a "${CTRL_PEAKS}" -b "${TREAT_PEAKS}" \
    > "${OUT_DIR}/lost_peaks.bed"

  # Shared: one merged coordinate system supported by both conditions.
  cat "${TREAT_PEAKS}" "${CTRL_PEAKS}" \
    | sort -k1,1 -k2,2n \
    | "${CONDA_PREFIX}/bin/bedtools" merge -i - \
    > "${OUT_DIR}/consensus_peaks.bed"

  "${CONDA_PREFIX}/bin/bedtools" intersect -u \
    -a "${OUT_DIR}/consensus_peaks.bed" -b "${TREAT_PEAKS}" \
    | "${CONDA_PREFIX}/bin/bedtools" intersect -u \
        -a - -b "${CTRL_PEAKS}" \
    > "${OUT_DIR}/shared_regions.bed"

  cp "${OUT_DIR}/shared_regions.bed" "${OUT_DIR}/background_peaks.bed"

  {
    printf 'category\tn_regions\n'
    printf 'gained\t%s\n' "$(wc -l < "${OUT_DIR}/gained_peaks.bed" | tr -d ' ')"
    printf 'lost\t%s\n' "$(wc -l < "${OUT_DIR}/lost_peaks.bed" | tr -d ' ')"
    printf 'shared\t%s\n' "$(wc -l < "${OUT_DIR}/shared_regions.bed" | tr -d ' ')"
  } > "${OUT_DIR}/summary.tsv"

  printf 'intersect\n' > "${OUT_DIR}/comparison_method.txt"

elif [ "${PEAK_COMPARISON_METHOD}" = "diffbind" ]; then
  echo "Option B (PEAK_COMPARISON_METHOD=diffbind): differential binding with DiffBind"

  if [ "${NREP}" -lt 3 ]; then
    echo "DiffBind requires at least 3 replicates per condition; NREP=${NREP}" >&2
    exit 1
  fi
  if [ "${REPLICATE_MODE}" != "keep" ]; then
    echo "DiffBind requires REPLICATE_MODE=keep so biological replicates remain separate" >&2
    exit 1
  fi

  "${CONDA_PREFIX}/bin/Rscript" scripts/06_diffbind.R \
    "results/01_nfcore_chipseq/bwa/merged_library" \
    "${PEAK_DIR}" "${OUT_DIR}" \
    "${ANTIBODY}" "${TREAT_LABEL}" "${CTRL_LABEL}" "${CELL_LINE}" \
    "${DIFFBIND_FDR}" "${DIFFBIND_LOG2FC}"

  printf 'diffbind\n' > "${OUT_DIR}/comparison_method.txt"

else
  echo "PEAK_COMPARISON_METHOD must be intersect or diffbind" >&2
  exit 1
fi

column -t "${OUT_DIR}/summary.tsv"
cat "${OUT_DIR}/comparison_method.txt"
echo "Peak classification results are in ${OUT_DIR}/"
