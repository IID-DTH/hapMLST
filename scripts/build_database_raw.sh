#!/bin/bash
# ./mlst_pipeline.sh ref_genome.fna gene_list mlst_matrix.tsv

SEQKIT="/datapool/software/anaconda3/envs/seqkit/bin/seqkit"
MAFFT="/datapool/software/anaconda3/envs/qiime2/bin/mafft"
SNP_SITES="/datapool/software/anaconda3/envs/carveme/bin/snp-sites"
LIB_pos="/datapool/home/lijr/lijr_datapool/project/20190514_MLST/result2601/01_hapMLST_tools/lib"

REF_GENOME=$1
GENE_LIST=$2
MLST_MATRIX=$3

mkdir -p blast_results alignments snps 
makeblastdb -in $REF_GENOME -dbtype nucl -out blast_db
bwa index  $REF_GENOME
while read GENE; do
  echo "Processing gene: $GENE"
  
  blastn -query ${GENE}.tfa -db blast_db -outfmt "6" | head -n1 > blast_results/${GENE}.blast
  CONTIG=$(cut -f2 blast_results/${GENE}.blast)
  START=$(cut -f9 blast_results/${GENE}.blast)
  END=$(cut -f10 blast_results/${GENE}.blast)
  

  if [ $START -gt $END ]; then
    $SEQKIT subseq --chr "$CONTIG" -r "$END:$START" $REF_GENOME | \
      $SEQKIT seq -r -p -w 0 -t dna > "alignments/ref_${GENE}.fasta"
  else
    $SEQKIT subseq --chr "$CONTIG" -r "$START:$END" $REF_GENOME -w 0 -t dna > "alignments/ref_${GENE}.fasta"
  fi


  #awk 'BEGIN{RS=">"; FS="\n"} $1 !~ /AP006726.1/ {if (NR>1) printf ">%s", $0}' \
    #"alignments/ref_${GENE}.fasta" > "alignments/tmp" && \
   # mv "alignments/tmp" "alignments/ref_${GENE}.fasta"


  cat alignments/ref_${GENE}.fasta ${GENE}.tfa > alignments/all_${GENE}.fasta
  $MAFFT --auto alignments/all_${GENE}.fasta > alignments/aligned_${GENE}.fasta
  $SNP_SITES -v -o snps/${GENE}.vcf alignments/aligned_${GENE}.fasta
done < "$GENE_LIST"


for vcf in ./snps/*.vcf; do
  filename=$(basename "$vcf")
  awk -F'\t' '($10 != "1" || /^#/)' "$vcf" > "./snps/filtered_${filename}"
done


for vcf_file in ./snps/filtered_*.vcf; do
    filename=$(basename "$vcf_file") 
    prefix=${filename#filtered_}     
    prefix=${prefix%.vcf}            
    echo " $prefix"

    aligned_file="./alignments/aligned_${prefix}.fasta"
    gap_info="./snps/gap_info_${prefix}.txt"
    output_file="./snps/adjusted_${prefix}.vcf"


    awk 'BEGIN{RS=">"; FS="\n"}
     NR>1 {
       seq = ""
       for(i=2; i<=NF; i++) seq = seq $i
       
       in_gap = 0
       gap_count = 0
       for(i=1; i<=length(seq); i++) {
         c = substr(seq,i,1)
         if(c == "-") {
           if(!in_gap) { start=i; in_gap=1 }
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
       if(gap_count == 0) print "NO_GAP"  
       exit
     }' "$aligned_file" > "$gap_info"
  

    if grep -q "NO_GAP" "$gap_info"; then

      cp "$vcf_file" "$output_file"
      echo " $prefix "
    else
      awk 'BEGIN{FS="\t"; OFS="\t"}
           NR==FNR {
             split($0,a,":")
             gaps[++c]=a[1]+0
             lengths[c]=a[2]+0
             next
           }
           FNR==1 {
             for(i=1;i<=c;i++) {
               max=i
               for(j=i+1;j<=c;j++) if(gaps[j]>gaps[max]) max=j
               tmp=gaps[i]; gaps[i]=gaps[max]; gaps[max]=tmp
               tmp=lengths[i]; lengths[i]=lengths[max]; lengths[max]=tmp
             }
           }
           /^#/ {print; next}
           {
             pos=$2           
             for(i=1;i<=c;i++) if(pos>gaps[i]) pos-=lengths[i]
             $2=pos
             print
           }' "$gap_info" "$vcf_file" > "$output_file"
    fi

    rm -f "$gap_info"
    echo " $output_file"
    echo "--------------------------------"
done

for vcf in ./snps/adjusted_*.vcf; do
    filename=$(basename "$vcf")
    intermediate="./snps/split_${filename#adjusted_}"
    bcftools norm -m -any "$vcf" -o "$intermediate"
    
    output_name="${intermediate#./snps/split_}"
    bcftools view -e 'ALT="*"' "$intermediate" -o "./snps/final_${output_name}"
done

sh ${LIB_pos}/09_pos_trans.sh

perl ${LIB_pos}/10_gene2ST.pl $MLST_MATRIX > final_matrix.tsv

echo "Pipeline completed successfully!"

echo "Processing final matrix..."
awk -F'\t' '
BEGIN {
    OFS = FS
}

NR == 1 {
    print
    next
}

{
    split($1, parts, "_")
    st_num = parts[2] + 0
    
    fingerprint = ""
    for (i=2; i<=NF; i++) {
        fingerprint = fingerprint $i (i<NF ? "|" : "")
    }
    
    if (!(fingerprint in min_st) || st_num < min_st[fingerprint]["num"]) {
        min_st[fingerprint]["num"] = st_num
        min_st[fingerprint]["line"] = $0
        min_st[fingerprint]["full_id"] = $1
    }
}

END {
    n = asorti(min_st, sorted_fingerprints)
    for (i=1; i<=n; i++) {
        fingerprints[sorted_fingerprints[i]] = min_st[sorted_fingerprints[i]]["num"]
    }
    
    n = asorti(fingerprints, sorted_st, "@val_num_asc")
    for (i=1; i<=n; i++) {
        print min_st[sorted_st[i]]["line"]
    }
}
' final_matrix.tsv > final_matrix.tmp && mv final_matrix.tmp final_matrix.tsv

awk '
NR==1 {
    for (i=2; i<=NF; i++) { 
        n = length($i)
        alt = substr($i, n, 1)
        temp = substr($i, 1, n-2)  
        pos_idx = match(temp, /_[0-9]+$/)
        
        if (pos_idx > 0) {
            chrom = substr(temp, 1, pos_idx-1)
            pos = substr(temp, pos_idx+1)
            print chrom "\t" pos
        }
    }
}' final_matrix.tsv | sort -u -k2,2n > ST.sites

awk '
NR==1 { 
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
}' final_matrix.tsv > all_ST.pos

awk 'BEGIN {OFS="\t"; print "Ref_contig\tStart\tEnd\tDirection"} 

    $9 > $10 {print $2, $10, $9, "reverse"} 

    $9 <= $10 {print $2, $9, $10, "forward"}' ./blast_results/*blast > gene_directions.tsv
  

echo "Pipeline completed successfully! Final matrix saved to final_matrix.tsv"