#!/usr/bin/env bash
# Group NFRs by H3K27ac change (gained, lost, shared) and plot the signal
# centred on the NFRs (protocol steps 31-38; Figure 2).
set -e

source resources/project.cfg
HT="${RESULTS}/03_histrader"
DB="${RESULTS}/04_simple_h3k27ac_change"
OUT="${RESULTS}/05_nfr_sets"; mkdir -p "${OUT}"
BEDTOOLS="${CONDA_PREFIX}/bin/bedtools"
COMPUTE_MATRIX="${CONDA_PREFIX}/bin/computeMatrix"
PLOT_PROFILE="${CONDA_PREFIX}/bin/plotProfile"
DHT_BIGWIG="${RESULTS}/02_macs2/${ANTIBODY}_${TREAT_LABEL}.condition.spmr.bw"
VEH_BIGWIG="${RESULTS}/02_macs2/${ANTIBODY}_${CTRL_LABEL}.condition.spmr.bw"

# --- condition-level NFR sets -------------------------------------------
# HisTrader was run once per condition using the canonical condition-level
# peaks and signal selected in steps 13-18.
for COND in "${CTRL_LABEL}" "${TREAT_LABEL}"; do
  for MODE in all maxvalley; do
    cp "${HT}/${ANTIBODY}_${COND}.${MODE}.nfr.bed" \
       "${OUT}/${COND}.${MODE}.nfr.condition.bed"
  done
done

# --- assign NFRs to gained / lost / background --------------------------
# Gained and shared peaks are represented by treated-condition NFRs. Lost
# peaks are control-specific, so their NFRs must come from the control
# HisTrader call. -f 1.0: the NFR must lie entirely inside the region.
"${BEDTOOLS}" intersect -u -f 1.0 \
    -a "${OUT}/${TREAT_LABEL}.maxvalley.nfr.condition.bed" \
    -b "${DB}/gained_peaks.bed" \
  > "${OUT}/nfr.gained.bed"

"${BEDTOOLS}" intersect -u -f 1.0 \
    -a "${OUT}/${CTRL_LABEL}.maxvalley.nfr.condition.bed" \
    -b "${DB}/lost_peaks.bed" \
  > "${OUT}/nfr.lost.bed"

"${BEDTOOLS}" intersect -u -f 1.0 \
    -a "${OUT}/${TREAT_LABEL}.maxvalley.nfr.condition.bed" \
    -b "${DB}/background_peaks.bed" \
  > "${OUT}/nfr.background.bed"

for CAT in gained lost background; do
  if [ ! -s "${OUT}/nfr.${CAT}.bed" ]; then
    echo "ERROR: no ${CAT} NFRs were found" >&2
    exit 1
  fi
  echo -e "${CAT}\t$(wc -l < "${OUT}/nfr.${CAT}.bed")"
done

# --- treated-specific / shared / control-specific NFR overlap -----------
"${BEDTOOLS}" intersect -v -a "${OUT}/${TREAT_LABEL}.all.nfr.condition.bed" \
  -b "${OUT}/${CTRL_LABEL}.all.nfr.condition.bed" > "${OUT}/venn.${TREAT_LABEL}_only.bed"
"${BEDTOOLS}" intersect -v -a "${OUT}/${CTRL_LABEL}.all.nfr.condition.bed" \
  -b "${OUT}/${TREAT_LABEL}.all.nfr.condition.bed" > "${OUT}/venn.${CTRL_LABEL}_only.bed"
"${BEDTOOLS}" intersect -u -a "${OUT}/${TREAT_LABEL}.all.nfr.condition.bed" \
  -b "${OUT}/${CTRL_LABEL}.all.nfr.condition.bed" > "${OUT}/venn.shared.bed"
wc -l "${OUT}"/venn.*.bed

# --- optional: NFR sequences for other motif tools (not used later) -----
for CAT in gained background; do
  "${BEDTOOLS}" getfasta -fi "${GENOME_FA}" -bed "${OUT}/nfr.${CAT}.bed" \
    -fo "${OUT}/nfr.${CAT}.fa"
done

# --- signal centred on the NFRs (Figure 2) ------------------------------
# Expect two H3K27ac humps (the flanking nucleosomes) around a central dip.
"${COMPUTE_MATRIX}" reference-point \
  --referencePoint center \
  -S "${DHT_BIGWIG}" "${VEH_BIGWIG}" \
  -R "${OUT}/nfr.gained.bed" "${OUT}/nfr.background.bed" \
     "${OUT}/nfr.lost.bed" \
  -b 2000 -a 2000 --binSize 25 --missingDataAsZero \
  --numberOfProcessors "${THREADS}" \
  -o "${OUT}/nfr_centred.matrix.gz"

"${CONDA_PREFIX}/bin/python" scripts/07_plot_nfr_heatmap.py

# --- optional control: the same signal centred on gained-peak midpoints --
# This profile should not show the central dip.
"${COMPUTE_MATRIX}" reference-point --referencePoint center \
  -S "${DHT_BIGWIG}" \
  -R "${DB}/gained_peaks.bed" \
  -b 2000 -a 2000 --binSize 25 --missingDataAsZero -p "${THREADS}" \
  -o "${OUT}/peak_centred.matrix.gz"
"${PLOT_PROFILE}" -m "${OUT}/peak_centred.matrix.gz" -o "${OUT}/fig_peak_centred_profile.pdf" \
  --refPointLabel "peak centre" --plotTitle "Same signal, centred on peak midpoints"

echo "Open ${OUT}/fig_nfr_centred_heatmap.png (Figure 2)."
