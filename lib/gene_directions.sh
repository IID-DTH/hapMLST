#!/bin/bash
awk 'BEGIN {OFS="\t"; print "Ref_contig\tStart\tEnd\tDirection"} 

    $9 > $10 {print $2, $10, $9, "reverse"} 

    $9 <= $10 {print $2, $9, $10, "forward"}' ./blast_results/*blast > gene_directions.tsv
  