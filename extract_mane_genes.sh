#!/bin/bash

gencode_v37="data/gencode_v37/gencode.v37.annotation.gtf"

# extract gene_id from MANE Select transcripts in GENCODE v37
grep -w 'tag "MANE_Select"' $gencode_v37 | grep -oP 'gene_id "\K[^"]+' | uniq | sort > data/gencode_v37/mane.gene_ids.txt

# extract gene coordinates for MANE Select genes
# output format: chr, start, end, strand, gene_id (tab separated, 0-based, half-open)
awk -F '\t' '$3 == "gene"' $gencode_v37 |\
grep -Ff "data/gencode_v37/mane.gene_ids.txt" |\
awk -F '\t' '{match($9, /gene_id "([^"]+)"/, a); print $1, $4-1, $5, $7, a[1]}' OFS="\t" |\
uniq | sort -k1,1 -k2,2n > data/gencode_v37/mane.v37.genes.bed