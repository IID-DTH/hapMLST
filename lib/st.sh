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