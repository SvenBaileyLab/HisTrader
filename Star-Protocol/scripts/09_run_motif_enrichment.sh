#!/usr/bin/env bash
# Treated-specific versus shared max-valley NFRs + SEA motif enrichment
# (protocol steps 46-52).
#
# Universe:   max-valley NFRs of the treated condition (steps 31-38).
# Foreground: treated NFRs with no genomic overlap with any control max-valley
#             NFR (file prefix DHT_specific).
# Background: treated NFRs that overlap a control max-valley NFR (file prefix
#             DHT_vehicle_shared). Keeping treated-condition coordinates makes
#             both sets come from the same HisTrader call and partitions the
#             universe exactly.
#
# SEA receives fixed 200-bp windows centred on each valley so sequence length
# cannot explain enrichment. The complete JASPAR vertebrate database is tested
# without specifying or prioritizing a target motif.
source resources/project.cfg

IN="${RESULTS}/05_nfr_sets"
OUT="${RESULTS}/05b_dht_specific_shared_maxvalley"
SEA_OUT="${OUT}/sea_dht_specific_vs_shared"
mkdir -p "${OUT}"

DHT="${IN}/${TREAT_LABEL}.maxvalley.nfr.condition.bed"
VEH="${IN}/${CTRL_LABEL}.maxvalley.nfr.condition.bed"
[[ -s "${DHT}" && -s "${VEH}" ]] || {
  echo "FATAL: condition-level max-valley inputs are missing; complete steps 31-38 first" >&2
  exit 1
}
[[ -s "${GENOME_FA}" && -s "${CHROM_SIZES}" && -s "${JASPAR_MEME}" ]] || {
  echo "FATAL: genome, chromosome sizes, or JASPAR motif database is missing" >&2
  exit 1
}

# Any genomic overlap with a control NFR means shared.
bedtools intersect -v -a "${DHT}" -b "${VEH}" \
  > "${OUT}/DHT_specific.maxvalley.bed"
bedtools intersect -u -a "${DHT}" -b "${VEH}" \
  > "${OUT}/DHT_vehicle_shared.maxvalley.bed"

# Sensitivity count: require >=50% reciprocal overlap. This is reported but
# not used as SEA input; it shows how much the shared count depends on the
# overlap definition.
bedtools intersect -u -f 0.5 -r -a "${DHT}" -b "${VEH}" \
  > "${OUT}/DHT_vehicle_shared.reciprocal50.maxvalley.bed"

# Standardize every tested sequence to 200 bp around the valley centre.
for SET in DHT_specific DHT_vehicle_shared; do
  awk 'BEGIN{OFS="\t"} {
         mid=int(($2+$3)/2); start=mid-100; if(start<0) start=0;
         print $1,start,mid+100
       }' "${OUT}/${SET}.maxvalley.bed" \
    | bedClip -truncate stdin "${CHROM_SIZES}" \
        "${OUT}/${SET}.center200.bed"
  bedtools getfasta -fi "${GENOME_FA}" \
    -bed "${OUT}/${SET}.center200.bed" \
    -fo "${OUT}/${SET}.center200.fa"
done

N_DHT=$(wc -l < "${DHT}" | tr -d ' ')
N_VEH=$(wc -l < "${VEH}" | tr -d ' ')
N_SPECIFIC=$(wc -l < "${OUT}/DHT_specific.maxvalley.bed" | tr -d ' ')
N_SHARED=$(wc -l < "${OUT}/DHT_vehicle_shared.maxvalley.bed" | tr -d ' ')
N_SHARED50=$(wc -l < "${OUT}/DHT_vehicle_shared.reciprocal50.maxvalley.bed" | tr -d ' ')

{
  printf 'metric\tvalue\n'
  printf 'treated_maxvalley_NFRs\t%s\n' "${N_DHT}"
  printf 'control_maxvalley_NFRs\t%s\n' "${N_VEH}"
  printf 'treated_specific_no_control_overlap\t%s\n' "${N_SPECIFIC}"
  printf 'treated_control_shared_any_overlap\t%s\n' "${N_SHARED}"
  printf 'treated_control_shared_reciprocal50\t%s\n' "${N_SHARED50}"
  printf 'SEA_window_bp\t200\n'
  printf 'treated_label\t%s\n' "${TREAT_LABEL}"
  printf 'control_label\t%s\n' "${CTRL_LABEL}"
  printf 'SEA_foreground\tDHT_specific (treated-specific)\n'
  printf 'SEA_background\tDHT_vehicle_shared (shared)\n'
} > "${OUT}/comparison_summary.tsv"

[[ "${N_DHT}" -eq $((N_SPECIFIC + N_SHARED)) ]] || {
  echo "FATAL: treated-specific and shared sets do not partition the treated NFRs" >&2
  exit 1
}
[[ "${N_SPECIFIC}" -gt 0 && "${N_SHARED}" -gt 0 ]] || {
  echo "FATAL: foreground or background is empty" >&2
  exit 1
}

sea --p "${OUT}/DHT_specific.center200.fa" \
    --n "${OUT}/DHT_vehicle_shared.center200.fa" \
    --m "${JASPAR_MEME}" \
    --align center --thresh "${SEA_EVALUE}" \
    --oc "${SEA_OUT}"

SEA_TSV="${SEA_OUT}/sea.tsv"
[[ -s "${SEA_TSV}" ]] || { echo "FATAL: SEA did not create ${SEA_TSV}" >&2; exit 1; }

# SEA orders reported motifs by significance; retain a compact overview.
awk 'BEGIN{n=0} /^#/ {next} {print; n++} n==26 {exit}' "${SEA_TSV}" \
  > "${OUT}/top25_SEA_motifs.tsv"

cat "${OUT}/comparison_summary.tsv"
echo
head -n 11 "${SEA_TSV}"
echo
echo "DONE: ${OUT}"
