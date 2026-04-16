#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

usage() {
  cat <<'EOF'
Usage:
  hapMLST_run.sh -n SAMPLE -1 FQ1 -2 FQ2 -s SPECIES -d DIR
                 [-t N] [-k]
                 [--min_sites N] [--min_qual N] [--min_diff N]
                 [--low_freq X] [--high_freq X] [--max_against N]
                 [--min_support_count N] [--out-st-support FILE]
                 [--em_rounds N]

Required:
  -n          Sample name/id
  -1          Read 1 fastq(.gz)
  -2          Read 2 fastq(.gz)
  -s          Species name (example: "Klebsiella pneumoniae")
  -d          Database base dir containing:
                DIR/SPECIES_folder/ref.fna
                DIR/SPECIES_folder/ST.sites
                DIR/SPECIES_folder/gene_directions.tsv
                DIR/SPECIES_folder/all_ST.pos
                DIR/SPECIES_folder/final_matrix.tsv

Optional:
  -t          bwa threads (default: 10)
  -k          keep tmp directory (default: delete tmp)

調参参数（对应 perl 中阈值/循环次数等）:
  --min_sites N           (default: 2)   for 03_filter_candidate_parameters.pl
  --min_qual N            (default: 2)
  --min_diff N            (default: 2)
  --low_freq X            (default: 0.05)
  --high_freq X          (default: 0.95)
  --max_against N        (default: 0)

  --min_support_count N  (default: 10)  for 06_allele_to_ST_linked.pl
  --out-st-support FILE  (default: PREFIX.ST_linked_support.tsv) for 06

  --em_rounds N           (default: 200) number of times running 07_EM_estimate_random.pl

Output:
  hapMLST_out_${sample}/
    - ${sample}.${species}.sorted.bam
    - ${sample}.${species}.sorted.bai
    - ${sample}.${species}.hapMLST.log
    - ${sample}.${species}.final.result   (filtered)
EOF
}

log() { echo "[$(date '+%F %T')] $*"; }
need_cmd(){ command -v "$1" >/dev/null 2>&1 || { echo "Error: missing command: $1" >&2; exit 1; }; }

# ---------- args ----------
SAMPLE=""
FQ1=""
FQ2=""
SPECIES_RAW=""
DATABASE=""
THREADS=10
KEEP_TMP=0

# ===== exposed tuning params (defaults = your current hard-coded values) =====
MIN_SITES=2
MIN_QUAL=2
MIN_DIFF=2
LOW_FREQ=0.05
HIGH_FREQ=0.95
MAX_AGAINST=0

MIN_SUPPORT_COUNT=10
# out-st-support file name depends on PREFIX; we keep empty here and fill later
OUT_ST_SUPPORT=""

EM_ROUNDS=200

while [[ $# -gt 0 ]]; do
  case "$1" in
    -h|--help) usage; exit 0 ;;

    -n) SAMPLE="${2:-}"; shift 2 ;;
    -1) FQ1="${2:-}"; shift 2 ;;
    -2) FQ2="${2:-}"; shift 2 ;;
    -s) SPECIES_RAW="${2:-}"; shift 2 ;;
    -d) DATABASE="${2:-}"; shift 2 ;;

    -t) THREADS="${2:-10}"; shift 2 ;;
    -k) KEEP_TMP=1; shift 1 ;;

    # ---- 03_filter_candidate_parameters thresholds ----
    --min_sites) MIN_SITES="${2:-2}"; shift 2 ;;
    --min_qual)  MIN_QUAL="${2:-2}"; shift 2 ;;
    --min_diff)  MIN_DIFF="${2:-2}"; shift 2 ;;
    --low_freq)  LOW_FREQ="${2:-0.05}"; shift 2 ;;
    --high_freq) HIGH_FREQ="${2:-0.95}"; shift 2 ;;
    --max_against) MAX_AGAINST="${2:-0}"; shift 2 ;;

    # ---- 06_allele_to_ST_linked options ----
    --min_support_count) MIN_SUPPORT_COUNT="${2:-10}"; shift 2 ;;
    --out-st-support) OUT_ST_SUPPORT="${2:-}"; shift 2 ;;

    # ---- EM rounds ----
    --em_rounds) EM_ROUNDS="${2:-200}"; shift 2 ;;

    *) echo "Unknown option: $1" >&2; usage; exit 1 ;;
  esac
done

[[ -n "$SAMPLE" ]] || { echo "Error: -n required" >&2; exit 1; }
[[ -n "$FQ1" ]] || { echo "Error: -1 required" >&2; exit 1; }
[[ -n "$FQ2" ]] || { echo "Error: -2 required" >&2; exit 1; }
[[ -n "$SPECIES_RAW" ]] || { echo "Error: -s required" >&2; exit 1; }
[[ -n "$DATABASE" ]] || { echo "Error: -d required" >&2; exit 1; }

# species folder name: replace spaces -> underscore
SPECIES="$(echo "$SPECIES_RAW" | sed 's/[[:space:]]\+/_/g')"

FQ1="$(readlink -f "$FQ1")"
FQ2="$(readlink -f "$FQ2")"
DATABASE="$(readlink -f "$DATABASE")"

[[ -f "$FQ1" ]] || { echo "Error: FQ1 not found: $FQ1" >&2; exit 1; }
[[ -f "$FQ2" ]] || { echo "Error: FQ2 not found: $FQ2" >&2; exit 1; }

# ---------- tools ----------
need_cmd bwa
need_cmd samtools
need_cmd bamToBed
need_cmd intersectBed
need_cmd perl
need_cmd sed
need_cmd awk
need_cmd sort
need_cmd uniq
need_cmd wc
need_cmd cp
need_cmd mv
need_cmd rm
need_cmd tee

# ---------- locate perl scripts under ./lib ----------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
HAPMLST_DIR="$(cd "${SCRIPT_DIR}/.."/lib && pwd)"

[[ -d "$HAPMLST_DIR" ]] || { echo "Error: perl lib dir not found: $HAPMLST_DIR" >&2; exit 1; }
for s in 01_mpileup2table_sample.pl 02_re_order_by_ref_pos.pl 03_filter_candidate_final.pl \
         04_reads_allele.pl 05_allele_anno_cal.pl 06_allele_to_ST.pl \
         07_EM_estimate_random.pl 08_calculateResidualSelect.pl; do
  [[ -f "${HAPMLST_DIR}/${s}" ]] || { echo "Error: missing ${HAPMLST_DIR}/${s}" >&2; exit 1; }
done

# ---------- database ----------
REF_DIR="${DATABASE}/${SPECIES}"
[[ -f "${REF_DIR}/ref.fna" ]] || { echo "Error: missing ${REF_DIR}/ref.fna" >&2; exit 1; }
[[ -f "${REF_DIR}/ST.sites" ]] || { echo "Error: missing ${REF_DIR}/ST.sites" >&2; exit 1; }
[[ -f "${REF_DIR}/gene_directions.tsv" ]] || { echo "Error: missing ${REF_DIR}/gene_directions.tsv" >&2; exit 1; }
[[ -f "${REF_DIR}/all_ST.pos" ]] || { echo "Error: missing ${REF_DIR}/all_ST.pos" >&2; exit 1; }
[[ -f "${REF_DIR}/final_matrix.tsv" ]] || { echo "Error: missing ${REF_DIR}/final_matrix.tsv" >&2; exit 1; }

# ---------- dirs ----------
OUT_DIR="hapMLST_out_${SAMPLE}"
PREFIX="${SAMPLE}.${SPECIES}"
TMP_DIR="${OUT_DIR}/tmp"

mkdir -p "$OUT_DIR" "$TMP_DIR"
LOG_FILE="${OUT_DIR}/${PREFIX}.hapMLST.log"
: > "$LOG_FILE"

exec > >(tee -a "$LOG_FILE") 2>&1

cleanup() {
  if [[ "$KEEP_TMP" -eq 1 ]]; then
    log "KEEP_TMP=1, keeping TMP_DIR: $TMP_DIR"
  else
    rm -rf "$TMP_DIR" >/dev/null 2>&1 || true
  fi
}
trap cleanup EXIT

WORKDIR_OLD="$(pwd)"
cd "$TMP_DIR"

# ---------- expected tmp files ----------
SORTED_BAM="${PREFIX}.sorted.bam"
SORTED_BAI="${PREFIX}.sorted.bam.bai"
MPILUP="${PREFIX}.mpileup"

FIRST_RES="${PREFIX}.first.res"
FINAL_RESULT_TMP="${PREFIX}.final.result"

# intermediate (tmp)
CANDI_POS_BED="${PREFIX}.candi.pos.bed"
CANDI_BAM="${PREFIX}.candi.bam"
CANDI_READS_BED="${PREFIX}.candi.reads.bed"
CANDI_READS_POS="${PREFIX}.candi.reads.pos"

# 01/02 outputs
POS_FREQ="${PREFIX}.pos_freq"

# names used by the other scripts (as in your original)
CANDI_POS="${PREFIX}.candi_pos"
CANDI_MAT="${PREFIX}.candi_mat"
READS_ALLELE="${PREFIX}.reads.allele"
ALLELE_ANNO="${PREFIX}.allele.anno"
ALLELE_COUNT="${PREFIX}.allele_count"
ANNO_ST="${PREFIX}.anno.ST"
ST_AGAINST="${PREFIX}.ST_against"
COUNT_MAT2="${PREFIX}.count.mat2"
FREQ_MAT2="${PREFIX}.freq.mat2"
FINAL_BOOT="${PREFIX}.final.boot"
FINAL_RES2="${PREFIX}.final.res2"
RESIDUAL="${PREFIX}.residual"

# fill default output name if not provided
if [[ -z "$OUT_ST_SUPPORT" ]]; then
  OUT_ST_SUPPORT="${PREFIX}.ST_linked_support.tsv"
fi

log "Start: sample=${SAMPLE} species_raw=${SPECIES_RAW} species=${SPECIES}"
log "TMP_DIR=${TMP_DIR}"
log "HAPMLST_DIR=${HAPMLST_DIR}"
log "REF_DIR=${REF_DIR}"

# log tuning params
log "Tuning params:"
log "  03_filter_candidate_parameters: --min_sites=${MIN_SITES} --min_qual=${MIN_QUAL} --min_diff=${MIN_DIFF} --low_freq=${LOW_FREQ} --high_freq=${HIGH_FREQ} --max_against=${MAX_AGAINST}"
log "  06_allele_to_ST_linked: --min_support_count=${MIN_SUPPORT_COUNT} --out-st-support=${OUT_ST_SUPPORT}"
log "  EM rounds: ${EM_ROUNDS}"

# ---------- mapping ----------
log "Mapping Start"
if [[ ! -f "$SORTED_BAM" ]]; then
  bwa mem -t "$THREADS" "${REF_DIR}/ref.fna" "$FQ1" "$FQ2" \
    | samtools view -h -bS -F4 -q20 - \
    | samtools sort -o "$SORTED_BAM"
fi
if [[ ! -f "$SORTED_BAI" ]]; then
  samtools index "$SORTED_BAM"
fi
log "Mapping Complete"

# ---------- mpileup ----------
log "mpileup Start"
if [[ ! -f "$MPILUP" ]]; then
  samtools mpileup --reverse-del "$SORTED_BAM" -l "${REF_DIR}/ST.sites" > "$MPILUP"
fi
log "mpileup Complete"

# ---------- perl 01/02 ----------
log "Perl 01/02 Start"
if [[ ! -f "$POS_FREQ" ]]; then
  perl "${HAPMLST_DIR}/01_mpileup2table_sample.pl" "${PREFIX}" "${REF_DIR}/gene_directions.tsv"
  perl "${HAPMLST_DIR}/02_re_order_by_ref_pos.pl" "${REF_DIR}/all_ST.pos" "${PREFIX}.pos" > "${POS_FREQ}"
fi
log "Perl 01/02 Complete"

# ---------- first filter ----------
log "First filter Start"
perl "${HAPMLST_DIR}/03_filter_candidate_parameters.pl" \
  --sample_pos_freq "${POS_FREQ}" \
  --mlst_mat_file   "${REF_DIR}/final_matrix.tsv" \
  --candi_pos_freq  "${PREFIX}.candi_pos" \
  --candi_mat_file  "${PREFIX}.candi_mat" \
  --min_sites ${MIN_SITES} \
  --min_qual  ${MIN_QUAL} \
  --min_diff  ${MIN_DIFF} \
  --low_freq  ${LOW_FREQ} \
  --high_freq ${HIGH_FREQ} \
  --max_against ${MAX_AGAINST} \
  > "$FIRST_RES"
log "First filter Complete"

line_count="$(wc -l < "$FIRST_RES" || echo 0)"
log "First filter line_count=${line_count}"

FINAL_RESULT_OUT="${OUT_DIR}/${PREFIX}.final.result"

if [[ "$line_count" -eq 1 ]]; then
  awk '{print $1"\t1"}' "$FIRST_RES" > "$FINAL_RESULT_TMP"
  log "Single ST found. Skip later steps."
else
  log "find reads allele Start"

  awk '{print $2"\t"$3-1"\t"$3}' "${PREFIX}.candi_pos" \
    | sort -k 1,1 -k 2,2n \
    | uniq > "$CANDI_POS_BED"

  samtools view "$SORTED_BAM" -L "$CANDI_POS_BED" -b > "$CANDI_BAM"
  bamToBed -i "$CANDI_BAM" > "$CANDI_READS_BED"
  intersectBed -b "$CANDI_POS_BED" -a "$CANDI_READS_BED" -loj > "$CANDI_READS_POS"

  perl "${HAPMLST_DIR}/04_reads_allele.pl" \
    "$CANDI_BAM" "$CANDI_READS_POS" "${REF_DIR}/gene_directions.tsv" > "$READS_ALLELE"

  log "find reads allele Complete"

  log "Second filter Start"
perl ${hapMLST_bin}/05_allele_anno_cal.pl "$READS_ALLELE" \
 "$CANDI_READS_POS" ${PREFIX}.allele.anno  ${PREFIX}.allele_count

  perl "${HAPMLST_DIR}/06_allele_to_ST_linked.pl" \
    --alle_count "$ALLELE_COUNT" \
    --mat "$PREFIX.candi_mat" \
    --anno_ST "${PREFIX}.anno.ST" \
    --against_ST "${PREFIX}.ST_against" \
    --min-support-count ${MIN_SUPPORT_COUNT} \
    --out-st-support "${OUT_ST_SUPPORT}"

  log "Second filter Complete"

  rm -f "$FINAL_BOOT" || true
  for i in $(seq 1 "$EM_ROUNDS"); do
    perl "${HAPMLST_DIR}/07_EM_estimate_random.pl" \
      "${PREFIX}.anno.ST" "$COUNT_MAT2" "$FREQ_MAT2" "$FINAL_RES2"
    awk -v r="$i" '{print $0"\t"r}' "$FINAL_RES2" >> "$FINAL_BOOT"
  done

  perl "${HAPMLST_DIR}/08_calculateResidualSelect.pl" \
    "${PREFIX}.candi_mat" "${PREFIX}.candi_pos" "$FINAL_BOOT" "$RESIDUAL" "$FINAL_RESULT_TMP"

  if [[ -f "$FINAL_RES2" ]]; then
    awk '$2 != 0' "$FINAL_RES2" > "${FINAL_RES2}.filtered" && mv -f "${FINAL_RES2}.filtered" "$FINAL_RES2"
  fi
  if [[ -f "$FINAL_RESULT_TMP" ]]; then
    awk '$2 != 0' "$FINAL_RESULT_TMP" > "${FINAL_RESULT_TMP}.filtered" && mv -f "${FINAL_RESULT_TMP}.filtered" "$FINAL_RESULT_TMP"
  fi
fi

# ---------- collect kept outputs ----------
cd "$WORKDIR_OLD"

[[ -f "${TMP_DIR}/${SORTED_BAM}" ]] || { echo "Error: missing bam in tmp: ${TMP_DIR}/${SORTED_BAM}" >&2; exit 1; }
[[ -f "${TMP_DIR}/${SORTED_BAI}" ]] || { echo "Error: missing bai in tmp: ${TMP_DIR}/${SORTED_BAI}" >&2; exit 1; }
[[ -f "${TMP_DIR}/${FINAL_RESULT_TMP}" ]] || { echo "Error: missing final result in tmp: ${TMP_DIR}/${FINAL_RESULT_TMP}" >&2; exit 1; }

cp -f "${TMP_DIR}/${SORTED_BAM}" "${OUT_DIR}/${PREFIX}.sorted.bam"
cp -f "${TMP_DIR}/${SORTED_BAI}" "${OUT_DIR}/${PREFIX}.sorted.bai"
cp -f "${TMP_DIR}/${FINAL_RESULT_TMP}" "${OUT_DIR}/${PREFIX}.final.result"

log "Done."
log "Kept outputs:"
log "  ${OUT_DIR}/${PREFIX}.sorted.bam"
log "  ${OUT_DIR}/${PREFIX}.sorted.bai"
log "  ${OUT_DIR}/${PREFIX}.final.result"
log "  ${OUT_DIR}/${PREFIX}.hapMLST.log"