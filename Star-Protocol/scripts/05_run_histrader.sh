#!/usr/bin/env bash
# Run HisTrader twice per condition on the condition-level signal and peaks
# from steps 13-18 (protocol steps 19-22). Optionally pass one condition label
# to process only that condition.

source resources/project.cfg

INPUT_DIR=results/02_macs2
OUTPUT_DIR=results/03_histrader
mkdir -p "${OUTPUT_DIR}"

CONDITIONS=("${TREAT_LABEL}" "${CTRL_LABEL}")
if [ -n "${1:-}" ]; then
  CONDITIONS=("$1")
fi

# Prevent numerical libraries from creating extra worker threads.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

for CONDITION in "${CONDITIONS[@]}"; do
  SIGNAL="${INPUT_DIR}/${ANTIBODY}_${CONDITION}.condition.spmr.bw"
  PEAKS="${INPUT_DIR}/${ANTIBODY}_${CONDITION}.condition.peaks.bed"
  PREFIX="${ANTIBODY}_${CONDITION}"

  if [ ! -s "${SIGNAL}" ] || [ ! -s "${PEAKS}" ]; then
    echo "Missing condition-level signal or peaks for ${CONDITION}; complete steps 13-18 first" >&2
    exit 1
  fi

  echo "Running HisTrader for ${CONDITION}"

  # All valleys: used for ATAC validation and descriptive overlaps.
  "${CONDA_PREFIX}/bin/python" -m histrader \
    --signal "${SIGNAL}" --peaks "${PEAKS}" \
    --method BOTH --step "${HT_STEP}" --nucSize "${HT_NUCSIZE}" \
    --maMulti "${HT_MAMULTI}" --mergeMulti "${HT_MERGEMULTI}" \
    --pMax "${HT_PMAX}" --filter "${HT_FILTER}" --minSize "${HT_MINSIZE}" \
    --out "${OUTPUT_DIR}/${PREFIX}.all"

  # Max valley (one NFR per peak): used for the primary motif analysis.
  # FASTA extraction is limited to this primary set to avoid loading the
  # complete genome during both HisTrader passes.
  "${CONDA_PREFIX}/bin/python" -m histrader \
    --signal "${SIGNAL}" --peaks "${PEAKS}" \
    --genome "${GENOME_FA}" --trim --trimSize 200 \
    --method BOTH --step "${HT_STEP}" --nucSize "${HT_NUCSIZE}" \
    --maMulti "${HT_MAMULTI}" --mergeMulti "${HT_MERGEMULTI}" \
    --pMax "${HT_PMAX}" --filter "${HT_FILTER}" --minSize "${HT_MINSIZE}" \
    --maxValley \
    --out "${OUTPUT_DIR}/${PREFIX}.maxvalley"

  "${CONDA_PREFIX}/bin/python" scripts/05_nfr_qc.py \
    --peaks "${PEAKS}" \
    --nfrs "${OUTPUT_DIR}/${PREFIX}.all.nfr.bed" \
    --missing "${OUTPUT_DIR}/${PREFIX}.all.missing.bed" \
    --output "${OUTPUT_DIR}/${PREFIX}.nfr_qc.tsv"
done

for CONDITION in "${CONDITIONS[@]}"; do
  echo "== ${CONDITION}"
  column -t "${OUTPUT_DIR}/${ANTIBODY}_${CONDITION}.nfr_qc.tsv"
done
echo "HisTrader results are in ${OUTPUT_DIR}/"
