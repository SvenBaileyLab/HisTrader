#!/usr/bin/env bash
# Validate HisTrader NFRs with ATAC-seq (protocol steps 39-45; Figure 3).
#
#   recovery:  of the reproducible ATAC peaks inside H3K27ac peaks, the
#              fraction that overlap at least one NFR
#   placement: distance from each NFR centre to the nearest ATAC summit
#   support:   fraction of NFRs with an ATAC summit within 150 bp
#
# The recovery denominator includes only ATAC peaks inside H3K27ac peaks.
# ATAC-seq also detects accessible sites without H3K27ac, which HisTrader
# cannot find by design.
source resources/project.cfg
N="${RESULTS}/05_nfr_sets"
OUT="${RESULTS}/06b_atac_validation"; mkdir -p "${OUT}"
BEDTOOLS="${CONDA_PREFIX}/bin/bedtools"
COMPUTE_MATRIX="${CONDA_PREFIX}/bin/computeMatrix"

# --- reproducible ATAC peaks and summits per condition ------------------
ATAC_REP="${RESULTS}/01b_nfcore_atacseq/bwa/merged_library/macs2/narrow_peak"
for COND in "${CTRL_LABEL}" "${TREAT_LABEL}"; do
  REP_PEAKS=("${ATAC_REP}/ATAC_${COND}_REP"*.mLb.clN_peaks.narrowPeak)
  [[ ${#REP_PEAKS[@]} -eq ${NREP_ATAC} && -f "${REP_PEAKS[0]}" ]] || {
    echo "FATAL: expected ${NREP_ATAC} ATAC peak files for ${COND}; found ${#REP_PEAKS[@]}" >&2
    exit 1
  }
  cat "${REP_PEAKS[@]}" \
    | "${BEDTOOLS}" intersect -v -a - -b "${BLACKLIST}" \
    | sort -k1,1 -k2,2n > "${OUT}/${COND}.atac.pooled.narrowPeak"

  # Bases covered by a peak in all replicates.
  "${BEDTOOLS}" multiinter -i "${REP_PEAKS[@]}" \
    | awk -v OFS='\t' -v n="${NREP_ATAC}" '$4>=n{print $1,$2,$3}' \
    | "${BEDTOOLS}" intersect -v -a - -b "${BLACKLIST}" \
    | "${BEDTOOLS}" merge -i - \
    > "${OUT}/${COND}.atac.reproducible.bed"

  # summits: narrowPeak col10 is the offset of the summit from col2
  awk -v OFS='\t' '{s=$2+$10; print $1,s,s+1,$4,$5}' "${OUT}/${COND}.atac.pooled.narrowPeak" \
    | sort -k1,1 -k2,2n > "${OUT}/${COND}.atac.summits.bed"
done

# --- recovery -----------------------------------------------------------
{
printf 'condition\tatac_peaks_total\tatac_in_H3K27ac\trecovered_by_NFR\trecovery_frac\n'
for COND in "${CTRL_LABEL}" "${TREAT_LABEL}"; do
  NFR="${N}/${COND}.all.nfr.condition.bed"
  K27_PEAKS="${RESULTS}/02_macs2/${ANTIBODY}_${COND}.condition.peaks.bed"
  TOT=$(wc -l < "${OUT}/${COND}.atac.reproducible.bed")

  # Conditional denominator: ATAC peaks overlapping the H3K27ac peaks
  # from the same condition.
  "${BEDTOOLS}" intersect -u -a "${OUT}/${COND}.atac.reproducible.bed" \
                        -b "${K27_PEAKS}" \
    > "${OUT}/${COND}.atac_in_k27.bed"
  DEN=$(wc -l < "${OUT}/${COND}.atac_in_k27.bed")

  # numerator: of those, how many are hit by at least one NFR
  NUM=$("${BEDTOOLS}" intersect -u -a "${OUT}/${COND}.atac_in_k27.bed" -b "${NFR}" | wc -l)
  awk -v c="${COND}" -v t="${TOT}" -v d="${DEN}" -v n="${NUM}" \
      'BEGIN{OFS="\t"; printf "%s\t%d\t%d\t%d\t%.4f\n", c,t,d,n,(d?n/d:0)}'
done
} | tee "${OUT}/recovery.tsv" | column -t

# --- placement: distance from NFR centre to the nearest ATAC summit ------
for COND in "${CTRL_LABEL}" "${TREAT_LABEL}"; do
  awk -v OFS='\t' '{c=int(($2+$3)/2); print $1,c,c+1}' "${N}/${COND}.all.nfr.condition.bed" \
    | sort -k1,1 -k2,2n > "${OUT}/${COND}.nfr_centres.bed"

  "${BEDTOOLS}" closest -d -t first \
    -a "${OUT}/${COND}.nfr_centres.bed" \
    -b "${OUT}/${COND}.atac.summits.bed" \
    > "${OUT}/${COND}.nfr_to_summit.tsv"
done

# --- support: NFRs with an ATAC summit within 150 bp ---------------------
{
printf 'condition\tn_NFR\tATAC_supported\tfrac\n'
for COND in "${CTRL_LABEL}" "${TREAT_LABEL}"; do
  NFR="${N}/${COND}.all.nfr.condition.bed"
  TOT=$(wc -l < "${NFR}")
  SUP=$("${BEDTOOLS}" window -w 150 -u -a "${NFR}" -b "${OUT}/${COND}.atac.summits.bed" | wc -l)
  "${BEDTOOLS}" window -w 150 -v -a "${NFR}" -b "${OUT}/${COND}.atac.summits.bed" \
    > "${OUT}/${COND}.nfr_without_atac.bed"
  awk -v c="${COND}" -v t="${TOT}" -v s="${SUP}" \
      'BEGIN{OFS="\t"; printf "%s\t%d\t%d\t%.4f\n", c,t,s,(t?s/t:0)}'
done
} | tee "${OUT}/nfr_atac_support.tsv" | column -t

# --- H3K27ac and ATAC-seq signal centred on the NFRs (Figure 3) ----------
# H3K27ac should dip where ATAC-seq signal peaks.
ATAC_BW="${RESULTS}/01b_nfcore_atacseq/bwa/merged_replicate/bigwig/ATAC_${TREAT_LABEL}.mRp.clN.bigWig"
K27_BW="${RESULTS}/02_macs2/${ANTIBODY}_${TREAT_LABEL}.condition.spmr.bw"

"${COMPUTE_MATRIX}" reference-point --referencePoint center \
  -S "${K27_BW}" "${ATAC_BW}" \
  -R "${N}/nfr.gained.bed" "${N}/nfr.background.bed" \
  -b 2000 -a 2000 --binSize 25 --missingDataAsZero \
  -p "${THREADS}" \
  -o "${OUT}/nfr_k27_vs_atac.matrix.gz"

"${CONDA_PREFIX}/bin/python" scripts/08_plot_atac_validation.py

# --- median NFR-to-summit distance --------------------------------------
# bedtools closest reports -1 when a chromosome has no ATAC summit.
for C in "${CTRL_LABEL}" "${TREAT_LABEL}"; do
  awk '$NF >= 0 {print $NF}' "${OUT}/${C}.nfr_to_summit.tsv" \
    | sort -n \
    | awk -v c="${C}" '{d[NR] = $1} END {print c, "median distance (bp):", d[int((NR + 1) / 2)]}'
done
