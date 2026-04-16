#!/bin/bash

VCF_DIR="./snps"
BLAST_DIR="./blast_results"
OUTPUT_DIR="./snps"

for vcf_file in ${VCF_DIR}/final_*.vcf; do
    
    base_name=$(basename "$vcf_file" .vcf)
    prefix=${base_name#final_}
    
    echo "Processing: $prefix"
    
    blast_file="${BLAST_DIR}/${prefix}.blast"
    
    if [[ ! -f "$blast_file" ]]; then
        echo "Warning: Missing BLAST file $blast_file"
        continue
    fi
    
    # ===== 修复：同时提取染色体名称、位置和方向 =====
    read chrom ref_start ref_end direction <<< $(awk '{
        chrom = $2
        if ($9 > $10) {
            print chrom, $10, $9, "reverse"
        } else {
            print chrom, $9, $10, "forward"
        }
        exit
    }' "$blast_file")
    
    echo "  Chromosome: $chrom, Range: $ref_start-$ref_end, Direction: $direction"
    
    awk -v chrom="$chrom" -v ref_start="$ref_start" -v ref_end="$ref_end" -v direction="$direction" '
    BEGIN {
        OFS = "\t"
        printed_header = 0
    }
    /^#CHROM/ {
        header = "pos"
        for (i=10; i<=NF; i++) header = header OFS $i
        print header
        printed_header = 1
        next
    }
    !/^#/ && printed_header {
        if (direction == "forward") {
            ref_pos = ref_start + $2 - 1
        } else {
            ref_pos = ref_end - $2 + 1
        }
        
        alt = $5
        
        # ===== 修复：使用动态提取的染色体名称 =====
        id = chrom "_" ref_pos "_" alt
        
        printf "%s", id
        for (i=10; i<=NF; i++) printf "\t%s", $i
        print ""
    }' "$vcf_file" > "${OUTPUT_DIR}/${prefix}_pos_map.tsv"
    
    echo "Completed: ${prefix}_pos_map.tsv"
done

echo "All files processed"