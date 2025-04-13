#!/bin/bash

# get the sequence (+/- 50 bp from the donor and acceptor site)
bedtools getfasta -fi data/gencode_v37/GRCh38.p13.genome.fa \
  -bed data/conserved_jucntions.bed \
  -fo conserved_junctions.fa -name

# make database for chimp genome
mkdir -p data/chimp_db
makeblastdb -in data/chimp_genome/mPanTro3-v2.0.fa -dbtype nucl -out data/chimp_db

# run blastn
blastn -query conserved_junctions.fa \
  -db chimp_db \
  -evalue 1e-5 \
  -outfmt 6 \
  -max_target_seqs 1 \
  -out blast_results.tsv

blastn -query your_query.fasta -db your_db -out detailed_alignment.txt -outfmt 0
