#!/usr/bin/env bash
# Option B (REPLICATE_MODE=keep), protocol step 17: build union peaks and a
# mean SPMR bigWig per condition from the per-replicate MACS2 output.

source resources/project.cfg

PEAK_DIR=results/02_macs2

for CONDITION in "${TREAT_LABEL}" "${CTRL_LABEL}"; do
  PEAK_FILES=("${PEAK_DIR}/${ANTIBODY}_${CONDITION}_REP"*.peaks.merged.bed)
  BIGWIG_FILES=("${PEAK_DIR}/${ANTIBODY}_${CONDITION}_REP"*.spmr.bw)

  if [ ! -f "${PEAK_FILES[0]}" ] || [ ! -f "${BIGWIG_FILES[0]}" ]; then
    echo "Missing replicate peak or bigWig files for ${CONDITION}" >&2
    exit 1
  fi

  UNION="${PEAK_DIR}/${ANTIBODY}_${CONDITION}.replicate_union.peaks.bed"
  cat "${PEAK_FILES[@]}" \
    | sort -k1,1 -k2,2n \
    | "${CONDA_PREFIX}/bin/bedtools" merge -i - \
    > "${UNION}"
  cp "${UNION}" "${PEAK_DIR}/${ANTIBODY}_${CONDITION}.condition.peaks.bed"

  # Calculate a running arithmetic mean, one bigWig and one CPU at a time.
  CURRENT="${PEAK_DIR}/.${ANTIBODY}_${CONDITION}.mean_1.bw"
  cp "${BIGWIG_FILES[0]}" "${CURRENT}"
  COUNT=1

  for BIGWIG in "${BIGWIG_FILES[@]:1}"; do
    NEXT_COUNT=$((COUNT + 1))
    OLD_WEIGHT=$(awk -v n="${NEXT_COUNT}" 'BEGIN {print (n-1)/n}')
    NEW_WEIGHT=$(awk -v n="${NEXT_COUNT}" 'BEGIN {print 1/n}')
    NEXT="${PEAK_DIR}/.${ANTIBODY}_${CONDITION}.mean_${NEXT_COUNT}.bw"

    "${CONDA_PREFIX}/bin/bigwigCompare" \
      --bigwig1 "${CURRENT}" \
      --bigwig2 "${BIGWIG}" \
      --operation add \
      --scaleFactors "${OLD_WEIGHT}:${NEW_WEIGHT}" \
      --binSize "${HT_STEP}" \
      --skipZeroOverZero \
      --numberOfProcessors 1 \
      --outFileName "${NEXT}"

    rm -f "${CURRENT}"
    CURRENT="${NEXT}"
    COUNT="${NEXT_COUNT}"
  done

  mv "${CURRENT}" "${PEAK_DIR}/${ANTIBODY}_${CONDITION}.condition.spmr.bw"
  echo "${CONDITION}: ${#PEAK_FILES[@]} replicate peak sets combined"
done

echo "Condition-level union peaks and mean signals are in results/02_macs2/"
