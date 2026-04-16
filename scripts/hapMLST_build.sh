#!/usr/bin/env bash
# =====================================================================
# hapMLST build - Automated Reference Database Builder
# =====================================================================
set -euo pipefail

usage() {
    cat >&2 <<EOF
=====================================================================
 hapMLST build - Automated Database Builder
=====================================================================
Usage:
  hapMLST build -p <pubmlst_dir> -s <species_name> [-d <db_dir>] [-r <ref.fna>] [-a <assembly_accession>] [-t <threads>] [-l <lib_dir>]

Required:
  -p   Directory containing PubMLST files (must contain *.tfa and *.txt)
  -s   Scientific species name (e.g. "Klebsiella pneumoniae")

Optional:
  -d   Output database directory (default: ./hapMLST_DB)
  -r   Local reference genome FASTA (.fna/.fa/.fasta); if provided, skip NCBI download
  -a   Specific NCBI assembly accession to download (e.g. GCF_000240185.1)
  -t   Threads to use (default: 8)
  -l   Library directory containing 09_pos_trans.sh and 10_gene2ST.pl (default: auto-detect)
  -h   Show this help message

Examples:
  hapMLST build -p ./pubmlst_kpn -s "Klebsiella pneumoniae"
  hapMLST build -p ./pubmlst_kpn -s "Klebsiella pneumoniae" -a GCF_000240185.1
  hapMLST build -p ./pubmlst_kpn -s "Klebsiella pneumoniae" -r ./my_ref.fna -t 16
  hapMLST build -p ./pubmlst_kpn -s "Klebsiella pneumoniae" -l /path/to/lib
=====================================================================
EOF
    exit 1
}

# Logging functions
log() {
    echo "[Info] $*" >&2
}

warn() {
    echo "[Warn] $*" >&2
}

die() {
    echo "[Error] $*" >&2
    exit 1
}

progress() {
    echo "==> $*" >&2
}

# Check for required commands
check_cmd() {
    command -v "$1" >/dev/null 2>&1 || die "Required command not found: $1"
}

# Find MLST profile matrix file
find_profile_file() {
    local dir="$1"
    local files=()
    
    while IFS= read -r f; do
        files+=("$f")
    done < <(find "$dir" -maxdepth 1 -type f -name "*.txt" ! -name "*info*" ! -name "*readme*" | sort)

    [[ ${#files[@]} -gt 0 ]] || die "No MLST matrix (*.txt) found in $dir"
    echo "${files[0]}"
}

# Download reference genome from NCBI RefSeq
download_reference_from_ncbi() {
    local species="$1"
    local out_fna="$2"
    local tmp_dir="$3"
    local accession="${4:-}"

    local summary="${tmp_dir}/assembly_summary_refseq.txt"
    local summary_url="https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/assembly_summary.txt"

    progress "Downloading NCBI assembly summary..."
    if ! curl -fsSL --max-time 300 "$summary_url" -o "$summary"; then
        die "Failed to download assembly_summary.txt from NCBI"
    fi

    local selected_line=""
    
    if [[ -n "$accession" ]]; then
        log "Using user-specified assembly accession: $accession"
        selected_line=$(awk -F'\t' -v acc="$accession" '
            BEGIN { IGNORECASE=1 }
            /^#/ { next }
            $1 == acc { print; exit }
        ' "$summary")
        [[ -n "$selected_line" ]] || die "Assembly accession '$accession' not found in assembly summary"
    else
        log "Selecting best RefSeq assembly for species: $species"
        selected_line=$(awk -F'\t' -v species="$species" '
            BEGIN {
                best_score = 999999
                species_lc = tolower(species)
            }
            /^#/ { next }
            {
                acc        = $1
                refcat     = tolower($5)
                org        = tolower($8)
                version    = tolower($11)
                level      = $12
                genome_rep = $14
                ftp        = $20

                if (ftp == "" || ftp == "na") next
                if (index(org, species_lc) != 1) next

                score = 1000
                if (refcat == "reference genome") score -= 300
                else if (refcat == "representative genome") score -= 200

                if (level == "Complete Genome") score -= 100
                else if (level == "Chromosome") score -= 50
                else if (level == "Scaffold") score -= 10

                if (version == "latest") score -= 20
                if (genome_rep == "Full") score -= 10

                if (score < best_score) {
                    best_score = score
                    best_line = $0
                }
            }
            END {
                if (best_line != "") print best_line
            }
        ' "$summary")
        [[ -n "$selected_line" ]] || die "No suitable RefSeq assembly found for species: $species"
    fi

    local asm_acc asm_org ftp_path asm_name fasta_url fasta_gz
    asm_acc=$(echo "$selected_line" | cut -f1)
    asm_org=$(echo "$selected_line" | cut -f8)
    ftp_path=$(echo "$selected_line" | cut -f20)

    ftp_path="${ftp_path/ftp:\/\//https://}"
    asm_name=$(basename "$ftp_path")
    fasta_url="${ftp_path}/${asm_name}_genomic.fna.gz"
    fasta_gz="${tmp_dir}/${asm_name}_genomic.fna.gz"

    log "Selected assembly: ${asm_acc} (${asm_org})"
    progress "Downloading reference genome..."
    
    if ! curl -fsSL --max-time 600 -# "$fasta_url" -o "$fasta_gz"; then
        die "Failed to download genome FASTA: $fasta_url"
    fi

    progress "Extracting genome FASTA..."
    if ! gzip -dc "$fasta_gz" > "$out_fna"; then
        die "Failed to extract genome FASTA"
    fi

    [[ -s "$out_fna" ]] || die "Downloaded reference genome is empty"
    rm -f "$fasta_gz"

    echo "$asm_acc" > "${tmp_dir}/selected_assembly.txt"
    echo "$asm_org" > "${tmp_dir}/selected_organism.txt"
}

# Extract gene reference sequences from reference genome
extract_gene_reference() {
    local gene="$1"
    local blast_out="$2"
    local ref_genome="$3"
    local output_fasta="$4"

    [[ -s "$blast_out" ]] || return 1

    local contig start end
    contig=$(cut -f2 "$blast_out")
    start=$(cut -f9 "$blast_out")
    end=$(cut -f10 "$blast_out")

    if [[ "$start" -gt "$end" ]]; then
        seqkit subseq --chr "$contig" -r "$end:$start" "$ref_genome" \
            | seqkit seq -r -p -w 0 -t dna > "$output_fasta" || return 1
    else
        seqkit subseq --chr "$contig" -r "$start:$end" "$ref_genome" -w 0 -t dna > "$output_fasta" || return 1
    fi

    [[ -s "$output_fasta" ]] || return 1
    return 0
}

# Align sequences and call variants
process_gene_variants() {
    local gene="$1"
    local ref_fasta="$2"
    local gene_tfa="$3"
    local aln_fasta="$4"
    local raw_vcf="$5"
    local threads="$6"

    local all_fasta="${aln_fasta%/*}/all_${gene}.fasta"

    cat "$ref_fasta" "$gene_tfa" > "$all_fasta"

    if ! mafft --thread "$threads" --auto --quiet "$all_fasta" > "$aln_fasta" 2>/dev/null; then
        return 1
    fi

    if ! snp-sites -v -o "$raw_vcf" "$aln_fasta" >/dev/null 2>&1; then
        return 1
    fi

    if ! grep -qv '^#' "$raw_vcf"; then
        rm -f "$raw_vcf"
        return 1
    fi

    return 0
}

# Extract gap positions from aligned sequence
extract_gap_info() {
    local aligned_file="$1"
    local gap_info_file="$2"

    awk '
    BEGIN { RS=">"; FS="\n" }
    NR>1 {
        seq=""
        for(i=2;i<=NF;i++) seq=seq $i
        
        in_gap=0
        gap_count=0
        
        for(i=1;i<=length(seq);i++) {
            c=substr(seq,i,1)
            if(c=="-") {
                if(!in_gap) {
                    start=i
                    in_gap=1
                }
            } else if(in_gap) {
                print start ":" (i-start)
                gap_count++
                in_gap=0
            }
        }
        
        if(in_gap) {
            print start ":" (length(seq)-start+1)
            gap_count++
        }
        
        if(gap_count==0) print "NO_GAP"
        exit
    }' "$aligned_file" > "$gap_info_file"
}

# Adjust VCF positions based on gap information
adjust_vcf_positions() {
    local gap_info="$1"
    local filtered_vcf="$2"
    local adjusted_vcf="$3"

    if grep -q "NO_GAP" "$gap_info"; then
        cp "$filtered_vcf" "$adjusted_vcf"
        return 0
    fi

    awk '
    BEGIN { FS="\t"; OFS="\t" }
    NR==FNR {
        split($0,a,":")
        gaps[++c]=a[1]+0
        lens[c]=a[2]+0
        next
    }
    FNR==1 {
        for(i=1;i<=c;i++) {
            max=i
            for(j=i+1;j<=c;j++) if(gaps[j]>gaps[max]) max=j
            tmp=gaps[i]; gaps[i]=gaps[max]; gaps[max]=tmp
            tmp=lens[i]; lens[i]=lens[max]; lens[max]=tmp
        }
    }
    /^#/ { print; next }
    {
        pos=$2
        for(i=1;i<=c;i++) if(pos>gaps[i]) pos-=lens[i]
        $2=pos
        print
    }' "$gap_info" "$filtered_vcf" > "$adjusted_vcf"
}

# Normalize and filter final VCF files

# =====================================================================
# MAIN SCRIPT
# =====================================================================

DB_DIR="./hapMLST_DB"
PUB_DIR=""
SPECIES_NAME=""
LOCAL_REF=""
ASSEMBLY_ACCESSION=""
THREADS=8
LIB_DIR=""

# Parse command line arguments
while getopts "p:s:d:r:a:t:l:h" opt; do
    case "$opt" in
        p) PUB_DIR="$OPTARG" ;;
        s) SPECIES_NAME="$OPTARG" ;;
        d) DB_DIR="$OPTARG" ;;
        r) LOCAL_REF="$OPTARG" ;;
        a) ASSEMBLY_ACCESSION="$OPTARG" ;;
        t) THREADS="$OPTARG" ;;
        l) LIB_DIR="$OPTARG" ;;
        h|*) usage ;;
    esac
done

# Validate required arguments
[[ -n "${PUB_DIR:-}" ]] || die "Missing required argument: -p <pubmlst_dir>"
[[ -n "${SPECIES_NAME:-}" ]] || die "Missing required argument: -s <species_name>"
[[ -d "$PUB_DIR" ]] || die "PubMLST directory '$PUB_DIR' not found!"
[[ "$THREADS" =~ ^[0-9]+$ ]] || die "Threads must be a positive integer"
[[ "$THREADS" -ge 1 ]] || die "Threads must be >= 1"

if [[ -n "$LOCAL_REF" && -n "$ASSEMBLY_ACCESSION" ]]; then
    warn "Both -r and -a provided; local reference will be used"
fi

# Check for required commands
for cmd in awk sed grep sort head find perl bwa samtools makeblastdb blastn seqkit mafft snp-sites bcftools; do
    check_cmd "$cmd"
done

if [[ -z "$LOCAL_REF" ]]; then
    check_cmd curl
    check_cmd gzip
else
    [[ -f "$LOCAL_REF" ]] || die "Local reference FASTA not found: $LOCAL_REF"
fi

# Setup library path
if [[ -z "$LIB_DIR" ]]; then
    if [[ -z "${HAPMLST_LIB:-}" ]]; then
        SCRIPT_DIR="$( cd -P "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
        export HAPMLST_LIB="$(dirname "$SCRIPT_DIR")/lib"
    fi
    LIB_DIR="${HAPMLST_LIB}"
fi

# Verify required library scripts exist
[[ -f "${LIB_DIR}/09_pos_trans.sh" ]] || die "Cannot find ${LIB_DIR}/09_pos_trans.sh"
[[ -f "${LIB_DIR}/10_gene2ST.pl" ]] || die "Cannot find ${LIB_DIR}/10_gene2ST.pl"

# Create output directories
SPECIES_DIR_NAME="${SPECIES_NAME// /_}"
SPECIES_DB="${DB_DIR}/${SPECIES_DIR_NAME}"
mkdir -p "${SPECIES_DB}"/{blast_results,alignments,snps,tmp}

log "==========================================="
log "hapMLST Database Builder"
log "==========================================="
log "Species: ${SPECIES_NAME}"
log "Database directory: ${SPECIES_DB}"
log "Library directory: ${LIB_DIR}"
log "Threads: ${THREADS}"
log ""

# Step 1: Generate gene list from PubMLST files
progress "Step 1/7: Generating gene list from PubMLST..."
GENE_LIST="${SPECIES_DB}/genes.list"
find "$PUB_DIR" -maxdepth 1 -type f -name "*.tfa" \
    | sed 's#.*/##' \
    | sed 's/\.tfa$//' \
    | sort > "$GENE_LIST"

GENE_COUNT=$(wc -l < "$GENE_LIST" | awk '{print $1}')
[[ "$GENE_COUNT" -gt 0 ]] || die "No .tfa files found in $PUB_DIR"
log "Found $GENE_COUNT genes"

# Step 2: Locate MLST matrix
progress "Step 2/7: Locating MLST matrix..."
MLST_MATRIX=$(find_profile_file "$PUB_DIR")
cp "$MLST_MATRIX" "${SPECIES_DB}/mlst_profiles.txt"
log "Matrix: $(basename $MLST_MATRIX)"

# Step 3: Obtain reference genome
progress "Step 3/7: Obtaining reference genome..."
REF_GENOME="${SPECIES_DB}/ref.fna"

if [[ -n "$LOCAL_REF" ]]; then
    log "Using local reference: $(basename $LOCAL_REF)"
    cp "$LOCAL_REF" "$REF_GENOME"
    [[ -s "$REF_GENOME" ]] || die "Copied reference genome is empty"
    echo "LOCAL" > "${SPECIES_DB}/tmp/selected_assembly.txt"
    echo "${SPECIES_NAME}" > "${SPECIES_DB}/tmp/selected_organism.txt"
else
    download_reference_from_ncbi "$SPECIES_NAME" "$REF_GENOME" "${SPECIES_DB}/tmp" "${ASSEMBLY_ACCESSION}"
fi

log "Reference: $(du -h "$REF_GENOME" | cut -f1)"

# Step 4: Index reference and build BLAST database
progress "Step 4/7: Building indices and databases..."
log "Creating BWA index..."
bwa index "$REF_GENOME" >/dev/null 2>&1

log "Creating samtools index..."
samtools faidx "$REF_GENOME" >/dev/null 2>&1

log "Creating BLAST database..."
BLAST_DB="${SPECIES_DB}/tmp/blast_db"
makeblastdb -in "$REF_GENOME" -dbtype nucl -out "$BLAST_DB" >/dev/null 2>&1

# Step 5: Process genes and extract variants
progress "Step 5/7: Processing genes and extracting variants..."
PROCESSED=0
SKIPPED=0

while read -r GENE; do
echo "$GENE processing"
    [[ -n "$GENE" ]] || continue

    GENE_TFA="${PUB_DIR}/${GENE}.tfa"
    QUERY_FASTA="${SPECIES_DB}/tmp/${GENE}.query.fasta"
    BLAST_OUT="${SPECIES_DB}/blast_results/${GENE}.blast"
    REF_FASTA="${SPECIES_DB}/alignments/ref_${GENE}.fasta"
    ALL_FASTA="${SPECIES_DB}/alignments/all_${GENE}.fasta"
    ALN_FASTA="${SPECIES_DB}/alignments/aligned_${GENE}.fasta"
    RAW_VCF="${SPECIES_DB}/snps/${GENE}.vcf"
    FILTERED_VCF="${SPECIES_DB}/snps/filtered_${GENE}.vcf"
    ADJUSTED_VCF="${SPECIES_DB}/snps/adjusted_${GENE}.vcf"
    FINAL_VCF="${SPECIES_DB}/snps/final_${GENE}.vcf"
    GAP_INFO="${SPECIES_DB}/snps/gap_info_${GENE}.txt"
    split_vcf="${SPECIES_DB}/snps/split_${GENE}.vcf"
    [[ -f "$GENE_TFA" ]] || { warn "Missing: $GENE"; ((SKIPPED++)); continue; }

    # Get first sequence for BLAST
    seqkit head -n 1 "$GENE_TFA" > "$QUERY_FASTA" || { warn "Failed to extract query for $GENE"; ((SKIPPED++)); continue; }

    # BLAST search
    if ! blastn \
        -query "$QUERY_FASTA" \
        -db "$BLAST_DB" \
        -outfmt 6 \
        -max_target_seqs 1 \
        -max_hsps 1 \
        -num_threads "$THREADS" \
        2>/dev/null | head -n 1 > "$BLAST_OUT"; then
        warn "BLAST failed for $GENE"
        ((SKIPPED++))
        continue
    fi

    [[ -s "$BLAST_OUT" ]] || { warn "No BLAST hit: $GENE"; ((SKIPPED++)); continue; }

    # Extract reference sequence
    if ! extract_gene_reference "$GENE" "$BLAST_OUT" "$REF_GENOME" "$REF_FASTA"; then
        warn "Failed to extract reference for $GENE"
        ((SKIPPED++))
        continue
    fi

    # Align and call variants
    if ! process_gene_variants "$GENE" "$REF_FASTA" "$GENE_TFA" "$ALN_FASTA" "$RAW_VCF" "$THREADS"; then
        ((SKIPPED++))
        continue
    fi

    # Filter VCF (只保留非参考等位基因被调用的位点)
    awk -F'\t' -v OFS='\t' '/^#/ {print; next} {split($10,a,":"); if(a[1]!="1") print}' "$RAW_VCF" > "$FILTERED_VCF"
    
    if ! grep -qv '^#' "$FILTERED_VCF"; then
        warn "No variants after filtering: $GENE"
        ((SKIPPED++))
        rm -f "$RAW_VCF" "$FILTERED_VCF" "$ALN_FASTA"
        continue
    fi

    # Adjust positions based on gaps
    extract_gap_info "$ALN_FASTA" "$GAP_INFO"
    adjust_vcf_positions "$GAP_INFO" "$FILTERED_VCF" "$ADJUSTED_VCF"
   
    # Normalize and finalize
    bcftools norm -m -any "$ADJUSTED_VCF" -o "$split_vcf"
    bcftools view -e 'ALT="*"' "$split_vcf" -o "${FINAL_VCF}"

    # Clean up intermediate files
    rm -f "$GAP_INFO" "$RAW_VCF" "$FILTERED_VCF" "$QUERY_FASTA" "$ALL_FASTA" "$ADJUSTED_VCF"
echo "$GENE ended"
done < "$GENE_LIST"

FINAL_VCF_COUNT=$(find "${SPECIES_DB}/snps" -maxdepth 1 -type f -name "final_*.vcf" | wc -l)
log "Processed: $PROCESSED genes | Skipped: $SKIPPED genes | Final VCFs: $FINAL_VCF_COUNT"
[[ "$FINAL_VCF_COUNT" -gt 0 ]] || die "No final_*.vcf files generated"

# Step 6: Run original position transformation script
progress "Step 6/7: Running position transformation (09_pos_trans.sh)..."

cd "$SPECIES_DB"

# 调用原脚本处理位置和基因方向信息
if bash "${LIB_DIR}/09_pos_trans.sh"; then
    log "Position transformation completed successfully"
else
    warn "Position transformation script returned non-zero exit code"
fi



# Step 7: Run original matrix building script
progress "Step 7/7: Building final matrix (10_gene2ST.pl)..."

# 调用原Perl脚本构建最终矩阵
if perl "${LIB_DIR}/10_gene2ST.pl" "mlst_profiles.txt" > "final_matrix.tsv"; then
    log "Matrix building completed successfully"
else
    warn "Matrix building script returned non-zero exit code"
fi
cd - > /dev/null
# Verify final matrix was created
[[ -f "${SPECIES_DB}/final_matrix.tsv" ]] || die "final_matrix.tsv was not generated by 10_gene2ST.pl"
[[ -s "${SPECIES_DB}/final_matrix.tsv" ]] || die "final_matrix.tsv is empty"

# Copy to standard name if needed
if [[ -f "${SPECIES_DB}/final_matrix.tsv" ]]; then
    cp "${SPECIES_DB}/final_matrix.tsv" "${SPECIES_DB}/profiles.mat"
fi

# Create gene direction map (preserved from original script logic)
log "Creating gene direction map..."
{
    echo -e "Ref_contig\tStart\tEnd\tDirection"
    for blast_file in "${SPECIES_DB}"/blast_results/*.blast; do
        [[ -e "$blast_file" ]] || continue
        contig=$(cut -f2 "$blast_file")
        start=$(cut -f9 "$blast_file")
        end=$(cut -f10 "$blast_file")
        
        if [[ "$start" -gt "$end" ]]; then
            echo -e "${contig}\t${end}\t${start}\treverse"
        else
            echo -e "${contig}\t${start}\t${end}\tforward"
        fi
    done
} > "${SPECIES_DB}/gene_directions.tsv"

# Extract SNP sites information (if not already created by 09_pos_trans.sh)
if [[ ! -f "${SPECIES_DB}/ST.sites" ]]; then
    : > "${SPECIES_DB}/ST.sites"
    awk -F'\t' '
    NR==1 {
        for (i=2; i<=NF; i++) {
            id = $i
            n = split(id, a, "_")
            if (n >= 3) {
                pos = a[n-1]
                chr = a[1]
                for (j=2; j<=n-2; j++) chr = chr "_" a[j]
                print chr "\t" pos
            }
        }
    }' "${SPECIES_DB}/profiles.mat" | sort -u > "${SPECIES_DB}/ST.sites"
fi

if [[ ! -f "${SPECIES_DB}/all_ST.pos" ]]; then
    : > "${SPECIES_DB}/all_ST.pos"
    awk 'NR==1 { 
    for (i=2; i<=NF; i++) {  
        n = length($i)
        alt = substr($i, n, 1)
        temp = substr($i, 1, n-2)
        pos_idx = match(temp, /_[0-9]+$/)
        
        if (pos_idx > 0) {
            chrom = substr(temp, 1, pos_idx-1)
            pos = substr(temp, pos_idx+1)
            print chrom "\t" pos "\t" alt
        }
    }
}' "final_matrix.tsv" > "all_ST.pos"
fi 

# Create build information file
cat > "${SPECIES_DB}/build.info" <<EOF
species_name=${SPECIES_NAME}
species_dir=${SPECIES_DIR_NAME}
pubmlst_dir=${PUB_DIR}
mlst_matrix=$(basename "$MLST_MATRIX")
gene_count=${GENE_COUNT}
processed_genes=${PROCESSED}
skipped_genes=${SKIPPED}
final_vcf_count=${FINAL_VCF_COUNT}
reference=${REF_GENOME}
reference_source=$([[ -n "$LOCAL_REF" ]] && echo "local" || echo "ncbi_refseq")
assembly_accession=$(cat "${SPECIES_DB}/tmp/selected_assembly.txt" 2>/dev/null || echo "NA")
assembly_organism=$(cat "${SPECIES_DB}/tmp/selected_organism.txt" 2>/dev/null || echo "NA")
library_dir=${LIB_DIR}
threads=${THREADS}
build_date=$(date -u +'%Y-%m-%d %H:%M:%S UTC')
build_path=${SPECIES_DB}
EOF

# Summary
MATRIX_LINES=$(wc -l < "${SPECIES_DB}/profiles.mat" | awk '{print $1}')
SITES_COUNT=$(wc -l < "${SPECIES_DB}/ST.sites" | awk '{print $1}')

log "==========================================="
log "Build Summary"
log "==========================================="
log "Species: ${SPECIES_NAME}"
log "Database: ${SPECIES_DB}"
log "Genes: $GENE_COUNT (processed: $PROCESSED, skipped: $SKIPPED)"
log "Final VCFs: $FINAL_VCF_COUNT"
log "SNP positions: $SITES_COUNT"
log "Matrix rows: $((MATRIX_LINES-1)) STs"
log "Database size: $(du -sh "$SPECIES_DB" | cut -f1)"
log ""
log "✓ Database built successfully!"
log ""
log "Key files:"
log "  Reference:      ${SPECIES_DB}/ref.fna"
log "  MLST profiles:  ${SPECIES_DB}/mlst_profiles.txt"
log "  SNP positions:  ${SPECIES_DB}/ST.sites"
log "  Final matrix:   ${SPECIES_DB}/profiles.mat"
log "  Gene directions: ${SPECIES_DB}/gene_directions.tsv"
log "  Build info:     ${SPECIES_DB}/build.info"
log ""

exit 0