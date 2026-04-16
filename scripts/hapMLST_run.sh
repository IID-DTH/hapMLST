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

调参参数（对应 perl 中阈值/循环次数等）:
  --min_sites N           (default: 2)   for 03_filter_candidate_parameters.pl
  --min_qual N            (default: 2)
  --min_diff N            (default: 2)
  --low_freq X            (default: 0.05)
  --high_freq X           (default: 0.95)
  --max_against N         (default: 0)

  --min_support_count N   (default: 10)  for 06_allele_to_ST_linked.pl
  --out-st-support FILE   (default: PREFIX.ST_linked_support.tsv) for 06

  --em_rounds N           (default: 200) number of times running 07_EM_estimate_random.pl

Output:
  hapMLST_out_${sample}/
    - ${sample}.${species}.sorted.bam
    - ${sample}.${species}.sorted.bai
    - ${sample}.${species}.hapMLST.log
    - ${sample}.${species}.final.result
    - ${sample}.${species}.statistics.tsv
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

MIN_SITES=2
MIN_QUAL=2
MIN_DIFF=2
LOW_FREQ=0.05
HIGH_FREQ=0.95
MAX_AGAINST=0
MIN_SUPPORT_COUNT=10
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
    --min_sites) MIN_SITES="${2:-2}"; shift 2 ;;
    --min_qual)  MIN_QUAL="${2:-2}"; shift 2 ;;
    --min_diff)  MIN_DIFF="${2:-2}"; shift 2 ;;
    --low_freq)  LOW_FREQ="${2:-0.05}"; shift 2 ;;
    --high_freq) HIGH_FREQ="${2:-0.95}"; shift 2 ;;
    --max_against) MAX_AGAINST="${2:-0}"; shift 2 ;;
    --min_support_count) MIN_SUPPORT_COUNT="${2:-10}"; shift 2 ;;
    --em_rounds) EM_ROUNDS="${2:-200}"; shift 2 ;;
    *) echo "Unknown option: $1" >&2; usage; exit 1 ;;
  esac
done

[[ -n "$SAMPLE" ]] || { echo "Error: -n required" >&2; exit 1; }
[[ -n "$FQ1" ]] || { echo "Error: -1 required" >&2; exit 1; }
[[ -n "$FQ2" ]] || { echo "Error: -2 required" >&2; exit 1; }
[[ -n "$SPECIES_RAW" ]] || { echo "Error: -s required" >&2; exit 1; }
[[ -n "$DATABASE" ]] || { echo "Error: -d required" >&2; exit 1; }

SPECIES="$(echo "$SPECIES_RAW" | sed 's/[[:space:]]\+/_/g')"

FQ1="$(readlink -f "$FQ1")"
FQ2="$(readlink -f "$FQ2")"
DATABASE="$(readlink -f "$DATABASE")"

[[ -f "$FQ1" ]] || { echo "Error: FQ1 not found: $FQ1" >&2; exit 1; }
[[ -f "$FQ2" ]] || { echo "Error: FQ2 not found: $FQ2" >&2; exit 1; }

need_cmd bwa
need_cmd samtools
need_cmd bamToBed
need_cmd intersectBed
need_cmd perl

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
HAPMLST_DIR="$(cd "${SCRIPT_DIR}/.."/lib && pwd)"

[[ -d "$HAPMLST_DIR" ]] || { echo "Error: perl lib dir not found: $HAPMLST_DIR" >&2; exit 1; }
for s in 01_mpileup2table_sample.pl 02_re_order_by_ref_pos.pl 03_filter_candidate_parameters.pl \
         04_reads_allele.pl 05_allele_anno_cal.pl 06_allele_to_ST_linked.pl \
         07_EM_estimate_random.pl 08_calculateResidualSelect.pl; do
  [[ -f "${HAPMLST_DIR}/${s}" ]] || { echo "Error: missing ${HAPMLST_DIR}/${s}" >&2; exit 1; }
done

REF_DIR="${DATABASE}/${SPECIES}"
[[ -f "${REF_DIR}/ref.fna" ]] || { echo "Error: missing ${REF_DIR}/ref.fna" >&2; exit 1; }
[[ -f "${REF_DIR}/ST.sites" ]] || { echo "Error: missing ${REF_DIR}/ST.sites" >&2; exit 1; }
[[ -f "${REF_DIR}/gene_directions.tsv" ]] || { echo "Error: missing ${REF_DIR}/gene_directions.tsv" >&2; exit 1; }
[[ -f "${REF_DIR}/all_ST.pos" ]] || { echo "Error: missing ${REF_DIR}/all_ST.pos" >&2; exit 1; }
[[ -f "${REF_DIR}/final_matrix.tsv" ]] || { echo "Error: missing ${REF_DIR}/final_matrix.tsv" >&2; exit 1; }

OUT_DIR="$(cd . && pwd)/hapMLST_out_${SAMPLE}"
PREFIX="${SAMPLE}.${SPECIES}"
TMP_DIR="${OUT_DIR}/tmp"
LOG_FILE="${OUT_DIR}/${PREFIX}.hapMLST.log"
STAT_FILE="${OUT_DIR}/${PREFIX}.statistics.tsv"

mkdir -p "$OUT_DIR" "$TMP_DIR"
: > "$LOG_FILE"

exec > >(tee -a "$LOG_FILE") 2>&1

declare -A STATS
STATS["sample"]="$SAMPLE"
STATS["species"]="$SPECIES_RAW"
STATS["original_reads_r1"]=0
STATS["original_reads_r2"]=0
STATS["mapped_reads"]=0
STATS["avg_depth"]=0               
STATS["coverage_sites"]=0
STATS["covered_positions"]=0
STATS["first_filter_st_count"]=0
STATS["second_filter_st_count"]=0
STATS["final_st_count"]=0
STATS["is_single_st"]="no"
STATS["exit_status"]="success"
STATS["exit_step"]="completed"

write_stats() {
  local step="${1:-unknown}"
  
  {
    echo "Metric	Value"
    echo "===== Sample Info ====="
    echo "Sample	${STATS[sample]}"
    echo "Species	${STATS[species]}"
    echo "Exit_Status	${STATS[exit_status]}"
    echo "Exit_Step	${step}"
    
    echo ""
    echo "===== Raw Sequencing ====="
    echo "Original_Reads_R1	${STATS[original_reads_r1]}"
    echo "Original_Reads_R2	${STATS[original_reads_r2]}"
    local total_orig=$(( ${STATS[original_reads_r1]} + ${STATS[original_reads_r2]} ))
    echo "Original_Total_Reads	${total_orig}"
    
    echo ""
    echo "===== Mapping ====="
    echo "Mapped_Reads	${STATS[mapped_reads]}"
    # 删除: echo "Properly_Paired_Reads	${STATS[properly_paired_reads]}"
    if [[ ${STATS[original_reads_r1]} -gt 0 ]]; then
      local mapping_rate=$(awk "BEGIN {printf \"%.2f\", 50.0 * ${STATS[mapped_reads]} / ${STATS[original_reads_r1]}}")
      echo "Mapping_Rate(%)	${mapping_rate}"
    else
      echo "Mapping_Rate(%)	N/A"
    fi
    
    echo ""
    echo "===== Coverage ====="
    echo "Coverage_Sites_From_Mpileup	${STATS[coverage_sites]}"
    echo "Average_Depth	${STATS[avg_depth]}"
    echo "Covered_Positions_MLST	${STATS[covered_positions]}"
    
    echo ""
    echo "===== ST Filtering ====="
    echo "First_Filter_ST_Count	${STATS[first_filter_st_count]}"
    echo "Second_Filter_ST_Count	${STATS[second_filter_st_count]}"
    echo "Final_ST_Count	${STATS[final_st_count]}"
    echo "Is_Single_ST	${STATS[is_single_st]}"
    
    echo ""
    echo "===== Pipeline Parameters ====="
    echo "min_sites	${MIN_SITES}"
    echo "min_qual	${MIN_QUAL}"
    echo "min_diff	${MIN_DIFF}"
    echo "low_freq	${LOW_FREQ}"
    echo "high_freq	${HIGH_FREQ}"
    echo "max_against	${MAX_AGAINST}"
    echo "min_support_count	${MIN_SUPPORT_COUNT}"
    echo "em_rounds	${EM_ROUNDS}"
  } > "$STAT_FILE"
}

error_handler() {
  local line_no=$1
  local exit_code=$2
  
  log "ERROR: Script failed at line ${line_no} with exit code ${exit_code}"
  STATS["exit_status"]="failed"
  STATS["exit_step"]="line_${line_no}"
  
  write_stats "line_${line_no} (exit_code: ${exit_code})"
  log "Partial statistics written to: $STAT_FILE"
  
  cleanup
  exit "$exit_code"
}

cleanup() {
  if [[ "$KEEP_TMP" -eq 1 ]]; then
    log "KEEP_TMP=1, keeping TMP_DIR: $TMP_DIR"
  else
    rm -rf "$TMP_DIR" >/dev/null 2>&1 || true
  fi
}

trap 'error_handler ${LINENO} $?' ERR
trap cleanup EXIT

WORKDIR_OLD="$(pwd)"
cd "$TMP_DIR"

S01_PREFIX="s01_${PREFIX}"
S01_SORTED_BAM="${S01_PREFIX}.sorted.bam"
S01_SORTED_BAI="${S01_PREFIX}.sorted.bam.bai"
S01_MPILUP="${S01_PREFIX}.mpileup"
S01_POS_FREQ="${S01_PREFIX}.pos_freq"

S02_PREFIX="s02_${PREFIX}"
S02_FIRST_RES="${S02_PREFIX}.first.res"
S02_CANDI_POS="${S02_PREFIX}.candi_pos"
S02_CANDI_MAT="${S02_PREFIX}.candi_mat"

S03_PREFIX="s03_${PREFIX}"
S03_READS_ALLELE="${S03_PREFIX}.reads.allele"
S03_ALLELE_COUNT="${S03_PREFIX}.allele_count"
S03_ALLELE_ANNO="${S03_PREFIX}.allele.anno"
S03_ANNO_ST="${S03_PREFIX}.anno.ST"
S03_ST_AGAINST="${S03_PREFIX}.ST_against"
S03_OUT_ST_SUPPORT="${S03_PREFIX}.ST_linked_support.tsv"

S04_PREFIX="s04_${PREFIX}"
S04_COUNT_MAT2="${S04_PREFIX}.count.mat2"
S04_FREQ_MAT2="${S04_PREFIX}.freq.mat2"
S04_FINAL_RES2="${S04_PREFIX}.final.res2"
S04_FINAL_BOOT="${S04_PREFIX}.final.boot"

S05_PREFIX="s05_${PREFIX}"
S05_RESIDUAL="${S05_PREFIX}.residual"
S05_FINAL_RESULT="${S05_PREFIX}.final.result"

log "Start: sample=${SAMPLE} species_raw=${SPECIES_RAW} species=${SPECIES}"
log "WORKDIR_OLD=${WORKDIR_OLD}"
log "TMP_DIR=${TMP_DIR}"
log "HAPMLST_DIR=${HAPMLST_DIR}"
log "REF_DIR=${REF_DIR}"
log "Tuning params:"
log "  first_filter: --min_sites=${MIN_SITES} --min_qual=${MIN_QUAL} --min_diff=${MIN_DIFF} --low_freq=${LOW_FREQ} --high_freq=${HIGH_FREQ} --max_against=${MAX_AGAINST}"
log "  second_filter: --min_support_count=${MIN_SUPPORT_COUNT} --em_rounds=${EM_ROUNDS}"

# ========== STEP 01: MAPPING ==========
log ""
log "========================================"
log "STEP 01: Mapping (bwa + samtools + mpileup)"
log "========================================"

log "Counting original reads..."
count_reads_r1=$(
  if [[ "$FQ1" == *.gz ]]; then
    zcat "$FQ1" | grep -c '^+$' || echo 0
  else
    grep -c '^+$' "$FQ1" || echo 0
  fi
)
count_reads_r2=$(
  if [[ "$FQ2" == *.gz ]]; then
    zcat "$FQ2" | grep -c '^+$' || echo 0
  else
    grep -c '^+$' "$FQ2" || echo 0
  fi
)
STATS["original_reads_r1"]="$count_reads_r1"
STATS["original_reads_r2"]="$count_reads_r2"
log "  Original reads: R1=${count_reads_r1}, R2=${count_reads_r2}"
write_stats "01_counting_raw_reads"

log "Running bwa mem + samtools view + samtools sort..."
if [[ ! -f "$S01_SORTED_BAM" ]]; then
  bwa mem -t "$THREADS" "${REF_DIR}/ref.fna" "$FQ1" "$FQ2" \
    | samtools view -h -bS -F4 -q20 - \
    | samtools sort -o "$S01_SORTED_BAM"
fi
if [[ ! -f "$S01_SORTED_BAI" ]]; then
  samtools index "$S01_SORTED_BAM"
fi
log "  Mapping complete: ${S01_SORTED_BAM}"
write_stats "01_mapping"

log "Counting mapped reads..."
mapped_count=$(samtools view -c -F4 "$S01_SORTED_BAM")
STATS["mapped_reads"]="$mapped_count"
log "  Mapped reads: ${mapped_count}"
write_stats "01_counting_mapped_reads"

log "Running samtools mpileup..."
samtools mpileup --reverse-del "$S01_SORTED_BAM" -l "${REF_DIR}/ST.sites" | awk '$4!=0' > "$S01_MPILUP"

mpileup_lines=$(wc -l < "$S01_MPILUP" || echo 0)
STATS["coverage_sites"]="$mpileup_lines"
if [[ "$mpileup_lines" -gt 0 ]]; then
  avg_depth=$(awk '{sum+=$4; count++} END {if(count>0) printf "%.2f", sum/count; else print "0"}' "$S01_MPILUP")
  STATS["avg_depth"]="$avg_depth"
else
  STATS["avg_depth"]="0"
fi
log "  Coverage sites (mpileup): ${mpileup_lines}"
log "  Average depth: ${STATS[avg_depth]}"
write_stats "01_mpileup"

log "Running perl scripts (01_mpileup2table + 02_re_order_by_ref_pos)..."

  perl "${HAPMLST_DIR}/01_mpileup2table_sample.pl" "${S01_PREFIX}" "${REF_DIR}/gene_directions.tsv"
  perl "${HAPMLST_DIR}/02_re_order_by_ref_pos.pl" "${REF_DIR}/all_ST.pos" "${S01_PREFIX}.pos" |awk '$4!=0' > "${S01_POS_FREQ}"

covered_pos=$(cut -f 1,2 "$S01_POS_FREQ"|sort -u|wc -l )
STATS["covered_positions"]="$covered_pos"
log "  Covered MLST positions: ${covered_pos}"
log "  Output: ${S01_POS_FREQ}"
write_stats "01_perl_scripts"

log "STEP 01 COMPLETE: Mapping step finished"
log ""

# ========== STEP 02: FIRST FILTER ==========
log ""
log "========================================"
log "STEP 02: First Filter (03_filter_candidate_parameters)"
log "========================================"

log "Running 03_filter_candidate_parameters.pl..."
perl "${HAPMLST_DIR}/03_filter_candidate_parameters.pl" \
  --sample_pos_freq "${S01_POS_FREQ}" \
  --mlst_mat_file   "${REF_DIR}/final_matrix.tsv" \
  --candi_pos_freq  "${S02_CANDI_POS}" \
  --candi_mat_file  "${S02_CANDI_MAT}" \
  --min_sites ${MIN_SITES} \
  --min_qual  ${MIN_QUAL} \
  --min_diff  ${MIN_DIFF} \
  --low_freq  ${LOW_FREQ} \
  --high_freq ${HIGH_FREQ} \
  --max_against ${MAX_AGAINST} \
  > "$S02_FIRST_RES"

line_count="$(wc -l < "$S02_FIRST_RES" || echo 0)"
STATS["first_filter_st_count"]="$line_count"
log "  First filter ST count: ${line_count}"
log "  Output: ${S02_FIRST_RES}"
write_stats "02_first_filter"

log "STEP 02 COMPLETE: First filter finished"
log ""

# ========== CHECK FIRST FILTER RESULT ==========
log "========================================"
log "Checking first filter result..."
log "========================================"

if [[ "$line_count" -eq 0 ]]; then
  log "WARNING: First filter returned 0 ST candidates"
  log "No valid ST found after first filtering step"
  log "Possible causes:"
  log "  - Insufficient coverage depth"
  log "  - Poor read quality"
  log "  - Stringent filtering parameters"
  log "  - Sample may not match any ST in the database"
  log ""
  log "Skipping second filter and EM estimation steps"
  log "Creating empty final result file..."
  
  : > "$S05_FINAL_RESULT"  # Create empty file
  
  STATS["second_filter_st_count"]=0
  STATS["final_st_count"]=0
  STATS["is_single_st"]="no"
  STATS["exit_status"]="no_st_found"
  
  write_stats "02_zero_st_detected"
  
  log ""
  log "========================================"
  log "ANALYSIS TERMINATED: No ST candidates"
  log "========================================"
  log ""
else
  log "First filter passed with ${line_count} ST candidate(s)"
  log ""

  # ========== CHECK IF SINGLE ST ==========
  if [[ "$line_count" -eq 1 ]]; then
    log "========================================"
    log "STEP 03 & 04: Single ST Detected - Skipping Further Steps"
    log "========================================"
    log "Only 1 ST found, skipping second filter and EM estimation"
    
    awk '{print $1"\t1"}' "$S02_FIRST_RES" > "$S05_FINAL_RESULT"
    STATS["is_single_st"]="yes"
    STATS["second_filter_st_count"]=1
    STATS["final_st_count"]=1
    
    log "  Output: ${S05_FINAL_RESULT}"
    write_stats "03_04_single_st_skip"
    
    log "STEP 03 & 04 COMPLETE: Skipped second filter and EM (single ST)"
    log ""
  else
    # ========== STEP 03: SECOND FILTER ==========
    log "========================================"
    log "STEP 03: Second Filter (reads allele extraction + filtering)"
    log "========================================"

    log "Extracting reads allele ..."
    awk '{print $2"\t"$3-1"\t"$3}' "${S02_CANDI_POS}" \
      | sort -k 1,1 -k 2,2n \
      | uniq > "${S03_PREFIX}.candi.pos.bed"

    samtools view "$S01_SORTED_BAM" -L "${S03_PREFIX}.candi.pos.bed" -b > "${S03_PREFIX}.candi.bam"
    bamToBed -i "${S03_PREFIX}.candi.bam" > "${S03_PREFIX}.candi.reads.bed"
    intersectBed -b "${S03_PREFIX}.candi.pos.bed" -a "${S03_PREFIX}.candi.reads.bed" -loj > "${S03_PREFIX}.candi.reads.pos"

    perl "${HAPMLST_DIR}/04_reads_allele.pl" \
      "${S03_PREFIX}.candi.bam" "${S03_PREFIX}.candi.reads.pos" "${REF_DIR}/gene_directions.tsv" > "$S03_READS_ALLELE"
    log "  Reads allele extraction complete"
    log "  Output: ${S03_READS_ALLELE}"
    write_stats "03_reads_allele"

    log "Running second filter ..."
    perl ${HAPMLST_DIR}/05_allele_anno_cal.pl "${S03_READS_ALLELE}" \
      "${S02_CANDI_POS}" \
      "${S03_ALLELE_ANNO}"  \
      "${S03_ALLELE_COUNT}"

    perl "${HAPMLST_DIR}/06_allele_to_ST_linked.pl" \
      --alle_count "${S03_ALLELE_COUNT}" \
      --mat "$S02_CANDI_MAT" \
      --anno_ST "${S03_ANNO_ST}" \
      --against_ST "${S03_ST_AGAINST}" \
      --min-support-count ${MIN_SUPPORT_COUNT} \
      --out-st-support "${S03_OUT_ST_SUPPORT}"
    
    # ========== CHECK SECOND FILTER RESULT ==========
    second_filter_st=0
    if [[ -f "$S03_OUT_ST_SUPPORT" ]]; then
      second_filter_st=$(wc -l < "$S03_OUT_ST_SUPPORT" || echo 0)
      if [[ "$second_filter_st" -gt 0 ]]; then
        second_filter_st=$((second_filter_st - 1))  # 减去 header 行
      fi
      [[ "$second_filter_st" -lt 0 ]] && second_filter_st=0
    fi
    
    STATS["second_filter_st_count"]="$second_filter_st"
    log "  Second filter ST count: ${second_filter_st}"
    log "  Output: ${S03_OUT_ST_SUPPORT}"
    write_stats "03_second_filter"

    log "STEP 03 COMPLETE: Second filter finished"
    log ""

    # ========== CHECK IF SECOND FILTER RESULT IS ZERO ==========
    log "========================================"
    log "Checking second filter result..."
    log "========================================"

    if [[ "$second_filter_st" -eq 0 ]]; then
      log "WARNING: Second filter returned 0 ST candidates"
      log "No ST survived the second filtering step"
      log "Possible causes:"
      log "  - Insufficient read support for any ST"
      log "  - High min_support_count threshold (current: ${MIN_SUPPORT_COUNT})"
      log "  - Complex haplotype structure"
      log "  - Data quality issues"
      log ""
      log "Skipping EM estimation step"
      log "Creating empty final result file..."
      
      : > "$S05_FINAL_RESULT"  # Create empty file
      
      STATS["final_st_count"]=0
      STATS["exit_status"]="no_st_after_second_filter"
      
      write_stats "03_zero_st_after_filter"
      
      log ""
      log "========================================"
      log "ANALYSIS TERMINATED: No ST after second filter"
      log "========================================"
      log ""
    else
      log "Second filter passed with ${second_filter_st} ST candidate(s)"
      log ""

      # ========== STEP 04: EM ESTIMATION ==========
      log "========================================"
      log "STEP 04: EM Estimation (07_EM_estimate_random)"
      log "========================================"

      log "Running EM estimation (${EM_ROUNDS} rounds)..."
      rm -f "$S04_FINAL_BOOT" || true
      for i in $(seq 1 "$EM_ROUNDS"); do
        if [[ $((i % 50)) -eq 0 ]]; then
          log "  EM round: ${i}/${EM_ROUNDS}"
        fi
        perl "${HAPMLST_DIR}/07_EM_estimate_random.pl" \
          "${S03_ANNO_ST}" "$S04_COUNT_MAT2" "$S04_FREQ_MAT2" "$S04_FINAL_RES2"
        awk -v r="$i" '{print $0"\t"r}' "$S04_FINAL_RES2" >> "$S04_FINAL_BOOT"
      done
      
      log "  EM estimation complete"
      log "  Output: ${S04_FINAL_BOOT}"
      
      if [[ -f "$S04_FINAL_RES2" ]]; then
        awk '$2 != 0' "$S04_FINAL_RES2" > "${S04_FINAL_RES2}.filtered" && mv -f "${S04_FINAL_RES2}.filtered" "$S04_FINAL_RES2"
      fi
      
      write_stats "04_em_estimation"

      log "STEP 04 COMPLETE: EM estimation finished"
      log ""

      # ========== STEP 05: FINAL RESULT ==========
      log "========================================"
      log "STEP 05: Final Result (08_calculateResidualSelect)"
      log "========================================"

      log "Calculating residual and selecting best result..."
      perl "${HAPMLST_DIR}/08_calculateResidualSelect.pl" \
        "${S02_CANDI_MAT}" "${S02_CANDI_POS}" "$S04_FINAL_BOOT" "$S05_RESIDUAL" "$S05_FINAL_RESULT"
      
      if [[ -f "$S05_FINAL_RESULT" ]]; then
        awk '$2 != 0' "$S05_FINAL_RESULT" > "${S05_FINAL_RESULT}.filtered" && mv -f "${S05_FINAL_RESULT}.filtered" "$S05_FINAL_RESULT"
      fi
      
      log "  Residual calculation and selection complete"
      log "  Output: ${S05_FINAL_RESULT}"
      write_stats "05_residual_selection"

      log "STEP 05 COMPLETE: Final result ready"
      log ""
    fi
  fi
fi

# ========== COUNTING FINAL ST ==========
if [[ -f "$S05_FINAL_RESULT" ]]; then
  final_st_count=$(wc -l < "$S05_FINAL_RESULT" || echo 0)
  STATS["final_st_count"]="$final_st_count"
  log "Final ST count: ${final_st_count}"
  
  if [[ "$final_st_count" -eq 0 ]]; then
    log "WARNING: No ST in final result"
    STATS["exit_status"]="no_final_st"
  fi
else
  log "ERROR: Final result file not found: $S05_FINAL_RESULT"
  # 创建空文件而不是退出，以保持流程继续
  touch "$S05_FINAL_RESULT"
  final_st_count=0
  STATS["final_st_count"]=0
  log "Created empty final result file"
fi
write_stats "05_final_count"

# ========== COPY OUTPUTS ==========
log "Copying outputs to ${OUT_DIR}..."
cd "$WORKDIR_OLD"

[[ -f "${TMP_DIR}/${S01_SORTED_BAM}" ]] || { echo "Error: missing bam: ${TMP_DIR}/${S01_SORTED_BAM}" >&2; exit 1; }
[[ -f "${TMP_DIR}/${S01_SORTED_BAI}" ]] || { echo "Error: missing bai: ${TMP_DIR}/${S01_SORTED_BAI}" >&2; exit 1; }
[[ -f "${TMP_DIR}/${S05_FINAL_RESULT}" ]] || { echo "Error: missing final result: ${TMP_DIR}/${S05_FINAL_RESULT}" >&2; exit 1; }

cp -f "${TMP_DIR}/${S01_SORTED_BAM}" "${OUT_DIR}/${PREFIX}.sorted.bam"
cp -f "${TMP_DIR}/${S01_SORTED_BAI}" "${OUT_DIR}/${PREFIX}.sorted.bai"
cp -f "${TMP_DIR}/${S05_FINAL_RESULT}" "${OUT_DIR}/${PREFIX}.final.result"

log "Output collection complete"
write_stats "99_outputs_copied"

# ========== FINAL STATISTICS ==========

log ""
log "========================================"
log "FINAL SUMMARY"
log "========================================"
STATS["exit_status"]="success"
STATS["exit_step"]="completed"
write_stats "completed"

log ""
log "Sample: ${SAMPLE}"
log "Species: ${SPECIES_RAW}"
log "Total reads: $(( ${STATS[original_reads_r1]} + ${STATS[original_reads_r2]} ))"
log "Mapped reads: ${STATS[mapped_reads]}"
log "Coverage sites: ${STATS[coverage_sites]}"
log "Average depth: ${STATS[avg_depth]}"
log "Covered MLST positions: ${STATS[covered_positions]}"
log "First filter ST count: ${STATS[first_filter_st_count]}"
log "Second filter ST count: ${STATS[second_filter_st_count]}"
log "Final ST count: ${STATS[final_st_count]}"
log "Is_Single_ST: ${STATS[is_single_st]}"
log "Exit Status: ${STATS[exit_status]}"
log ""

log "========================================"
log "OUTPUT FILES"
log "========================================"
log "  ${OUT_DIR}/${PREFIX}.sorted.bam"
log "  ${OUT_DIR}/${PREFIX}.sorted.bai"
log "  ${OUT_DIR}/${PREFIX}.final.result"
log "  ${OUT_DIR}/${PREFIX}.statistics.tsv"
log "  ${OUT_DIR}/${PREFIX}.hapMLST.log"
log ""
log "TMP_DIR: ${TMP_DIR}"
log "KEEP_TMP: ${KEEP_TMP}"
log ""
log "========================================"
log "All done!"
log "========================================"