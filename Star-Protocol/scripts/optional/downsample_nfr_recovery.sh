#!/usr/bin/env bash
# Optional: depth sensitivity of NFR calling.
# Down-samples replicate 1 of the treated condition to 75, 50, 25, and 10% of
# its reads, calls peaks and all-valley NFRs again with the project.cfg
# settings, and measures ATAC-seq recovery at each depth (as in the
# depth-sensitivity analysis of Kirbizakis et al.). Run from the project
# folder after scripts/08_validate_with_atac.sh. Output:
# results/06b_atac_validation/downsample/depth_summary.tsv
set -e
source resources/project.cfg

BAMDIR="${RESULTS}/01_nfcore_chipseq/bwa/merged_library"
OUT="${RESULTS}/06b_atac_validation/downsample"; mkdir -p "${OUT}"
S="${ANTIBODY}_${TREAT_LABEL}_REP1"
AT="${RESULTS}/06b_atac_validation/${TREAT_LABEL}.atac_in_k27.bed"
[[ -s "${AT}" ]] || { echo "Run scripts/08_validate_with_atac.sh first (${AT} is missing)" >&2; exit 1; }

printf 'depth_frac\tn_peaks\tn_NFR\tatac_recovery\n' > "${OUT}/depth_summary.tsv"
for F in 0.75 0.50 0.25 0.10; do
  TAG="${S}.ds${F}"
  samtools view -@ "${THREADS}" -s "${F}" -b "${BAMDIR}/${S}.mLb.clN.sorted.bam" \
    > "${OUT}/${TAG}.bam"
  samtools index "${OUT}/${TAG}.bam"

  macs2 callpeak -t "${OUT}/${TAG}.bam" \
    -f BAMPE -g "${MACS_GSIZE}" --broad --broad-cutoff "${MACS_BROAD_CUTOFF}" \
    -q "${MACS_Q}" --nomodel --keep-dup all -B --SPMR \
    --outdir "${OUT}" -n "${TAG}" 2>/dev/null

  awk -v FE="${MIN_FOLD_ENRICHMENT}" 'BEGIN{OFS="\t"} $7>=FE' "${OUT}/${TAG}_peaks.broadPeak" \
    | bedtools intersect -v -a - -b "${BLACKLIST}" | sort -k1,1 -k2,2n > "${OUT}/${TAG}.peaks.bed"
  sort -k1,1 -k2,2n "${OUT}/${TAG}_treat_pileup.bdg" > "${OUT}/${TAG}.bdg"

  python -m histrader \
    --signal "${OUT}/${TAG}.bdg" --peaks "${OUT}/${TAG}.peaks.bed" \
    --method BOTH --step "${HT_STEP}" --nucSize "${HT_NUCSIZE}" --maMulti "${HT_MAMULTI}" \
    --mergeMulti "${HT_MERGEMULTI}" --pMax "${HT_PMAX}" --filter "${HT_FILTER}" \
    --minSize "${HT_MINSIZE}" --out "${OUT}/${TAG}"

  NP=$(wc -l < "${OUT}/${TAG}.peaks.bed")
  NN=$(wc -l < "${OUT}/${TAG}.nfr.bed")
  DEN=$(wc -l < "${AT}")
  NUM=$(bedtools intersect -u -a "${AT}" -b "${OUT}/${TAG}.nfr.bed" | wc -l)
  awk -v f="${F}" -v p="${NP}" -v n="${NN}" -v d="${DEN}" -v x="${NUM}" \
    'BEGIN{OFS="\t"; printf "%s\t%d\t%d\t%.4f\n", f,p,n,(d?x/d:0)}' >> "${OUT}/depth_summary.tsv"
  rm -f "${OUT}/${TAG}.bam" "${OUT}/${TAG}.bam.bai" "${OUT}/${TAG}.bdg"
done
column -t "${OUT}/depth_summary.tsv"
