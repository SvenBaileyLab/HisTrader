#!/usr/bin/env bash
# Plot the histone-mark signal centred on peaks and on their HisTrader
# max-valley NFRs (protocol steps 23-25; Figure 1).
# Only peaks that contain a max-valley NFR are used, so the peak-centred and
# NFR-centred heatmaps show the same peaks and have the same number of rows.

source resources/project.cfg

INPUT_DIR=results/02_macs2
NFR_DIR=results/03_histrader
OUTPUT_DIR=results/03b_peak_vs_nfr_heatmaps
mkdir -p "${OUTPUT_DIR}"

for CONDITION in "${TREAT_LABEL}" "${CTRL_LABEL}"; do
  SIGNAL_BW="${INPUT_DIR}/${ANTIBODY}_${CONDITION}.condition.spmr.bw"
  PEAKS="${INPUT_DIR}/${ANTIBODY}_${CONDITION}.condition.peaks.bed"
  NFRS="${NFR_DIR}/${ANTIBODY}_${CONDITION}.maxvalley.nfr.bed"

  PEAK_CENTERS="${OUTPUT_DIR}/${ANTIBODY}_${CONDITION}.peak_centers.bed"
  NFR_CENTERS="${OUTPUT_DIR}/${ANTIBODY}_${CONDITION}.NFR_midpoints.bed"
  MATRIX="${OUTPUT_DIR}/${ANTIBODY}_${CONDITION}.peak_vs_NFR.matrix.gz"

  echo "Preparing ${CONDITION} regions"
  # Centres of the peaks that contain a max-valley NFR (one NFR per peak).
  "${CONDA_PREFIX}/bin/bedtools" intersect -u -a "${PEAKS}" -b "${NFRS}" \
    | awk 'BEGIN {OFS="\t"} {mid=int(($2+$3)/2); print $1,mid,mid+1}' \
    > "${PEAK_CENTERS}"
  awk 'BEGIN {OFS="\t"} {mid=int(($2+$3)/2); print $1,mid,mid+1}' \
    "${NFRS}" > "${NFR_CENTERS}"

  N_PEAKS=$(wc -l < "${PEAK_CENTERS}" | tr -d ' ')
  N_NFRS=$(wc -l < "${NFR_CENTERS}" | tr -d ' ')
  echo "${CONDITION}: ${N_PEAKS} peaks, ${N_NFRS} max-valley NFRs"
  if [ "${N_PEAKS}" -ne "${N_NFRS}" ]; then
    echo "ERROR: peak and NFR counts differ for ${CONDITION}" >&2
    exit 1
  fi

  echo "Calculating the ${CONDITION} matrix"
  # --missingDataAsZero (not --skipZeros) keeps every row in both region sets.
  "${CONDA_PREFIX}/bin/computeMatrix" reference-point \
    --referencePoint center \
    --beforeRegionStartLength 1000 \
    --afterRegionStartLength 1000 \
    --regionsFileName "${PEAK_CENTERS}" "${NFR_CENTERS}" \
    --scoreFileName "${SIGNAL_BW}" \
    --missingDataAsZero \
    --numberOfProcessors 4 \
    --outFileName "${MATRIX}"
done

echo "Combining both conditions into one figure"
"${CONDA_PREFIX}/bin/python" scripts/05b_combine_peak_vs_nfr.py \
  "${ANTIBODY}" "${TREAT_LABEL}" "${CTRL_LABEL}"

echo "Figures are in ${OUTPUT_DIR}/"
