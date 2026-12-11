#!/usr/bin/env bash
# Call broad peaks and build SPMR signal tracks using REPLICATE_MODE in
# project.cfg (protocol steps 13-18).

source resources/project.cfg

BAM_DIR=results/01_nfcore_chipseq/bwa/merged_library
MERGED_BAM_DIR=results/01_nfcore_chipseq/bwa/condition_merged
OUT_DIR=results/02_macs2
mkdir -p "${MERGED_BAM_DIR}" "${OUT_DIR}" logs

call_peaks() {
  SAMPLE=$1
  BAM=$2

  echo "Calling broad peaks for ${SAMPLE}"

  "${CONDA_PREFIX}/bin/macs2" callpeak \
    -t "${BAM}" -f BAMPE -g "${MACS_GSIZE}" \
    --broad --broad-cutoff "${MACS_BROAD_CUTOFF}" -q "${MACS_Q}" \
    --nomodel --keep-dup all -B --SPMR \
    --outdir "${OUT_DIR}" -n "${SAMPLE}" \
    2> "logs/macs2_${SAMPLE}.log"

  awk -v cutoff="${MIN_FOLD_ENRICHMENT}" '$7 >= cutoff' \
      "${OUT_DIR}/${SAMPLE}_peaks.broadPeak" \
    | "${CONDA_PREFIX}/bin/bedtools" intersect -v -a - -b "${BLACKLIST}" \
    | sort -k1,1 -k2,2n \
    > "${OUT_DIR}/${SAMPLE}.filtered.bed"

  "${CONDA_PREFIX}/bin/bedtools" merge \
    -i "${OUT_DIR}/${SAMPLE}.filtered.bed" -c 7 -o max \
    > "${OUT_DIR}/${SAMPLE}.peaks.merged.bed"

  sort -k1,1 -k2,2n "${OUT_DIR}/${SAMPLE}_treat_pileup.bdg" \
    > "${OUT_DIR}/${SAMPLE}.spmr.bedGraph"
  "${CONDA_PREFIX}/bin/bedClip" -truncate \
    "${OUT_DIR}/${SAMPLE}.spmr.bedGraph" \
    "${CHROM_SIZES}" \
    "${OUT_DIR}/${SAMPLE}.spmr.clipped.bedGraph"
  "${CONDA_PREFIX}/bin/bedGraphToBigWig" \
    "${OUT_DIR}/${SAMPLE}.spmr.clipped.bedGraph" \
    "${CHROM_SIZES}" \
    "${OUT_DIR}/${SAMPLE}.spmr.bw"
  rm -f "${OUT_DIR}/${SAMPLE}.spmr.clipped.bedGraph"
}

if [ "${REPLICATE_MODE}" = "merge" ]; then
  echo "Option A (REPLICATE_MODE=merge): merge replicate BAMs before peak calling"

  for CONDITION in "${TREAT_LABEL}" "${CTRL_LABEL}"; do
    BAMS=("${BAM_DIR}/${ANTIBODY}_${CONDITION}_REP"*.mLb.clN.sorted.bam)
    if [ ! -f "${BAMS[0]}" ]; then
      echo "No BAM files found for ${CONDITION}" >&2
      exit 1
    fi

    SAMPLE="${ANTIBODY}_${CONDITION}"
    MERGED_BAM="${MERGED_BAM_DIR}/${SAMPLE}.merged.bam"

    echo "Merging ${#BAMS[@]} ${CONDITION} BAM files"
    "${CONDA_PREFIX}/bin/samtools" merge -f -@ 4 "${MERGED_BAM}" "${BAMS[@]}"
    "${CONDA_PREFIX}/bin/samtools" index -@ 4 "${MERGED_BAM}"
    call_peaks "${SAMPLE}" "${MERGED_BAM}"

    cp "${OUT_DIR}/${SAMPLE}.peaks.merged.bed" \
       "${OUT_DIR}/${SAMPLE}.condition.peaks.bed"
    cp "${OUT_DIR}/${SAMPLE}.spmr.bw" \
       "${OUT_DIR}/${SAMPLE}.condition.spmr.bw"
  done

elif [ "${REPLICATE_MODE}" = "keep" ]; then
  echo "Option B (REPLICATE_MODE=keep): call peaks separately for every replicate"

  for CONDITION in "${TREAT_LABEL}" "${CTRL_LABEL}"; do
    BAMS=("${BAM_DIR}/${ANTIBODY}_${CONDITION}_REP"*.mLb.clN.sorted.bam)
    if [ ! -f "${BAMS[0]}" ]; then
      echo "No BAM files found for ${CONDITION}" >&2
      exit 1
    fi

    for BAM in "${BAMS[@]}"; do
      SAMPLE=$(basename "${BAM}" .mLb.clN.sorted.bam)
      call_peaks "${SAMPLE}" "${BAM}"
    done
  done

  bash scripts/04b_make_union_peaks.sh

else
  echo "REPLICATE_MODE must be merge or keep in resources/project.cfg" >&2
  exit 1
fi

echo "Condition-level inputs for HisTrader:"
ls -lh "${OUT_DIR}"/*.condition.peaks.bed "${OUT_DIR}"/*.condition.spmr.bw
wc -l "${OUT_DIR}"/*.condition.peaks.bed
