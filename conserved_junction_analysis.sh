#!/bin/bash

# get the sequence (+/- 50 bp from the donor and acceptor site)
bedtools getfasta -fi data/gencode_v37/GRCh38.p13.genome.fa \
  -bed data/conserved_jucntions.bed \
  -fo conserved_junctions.fa -name

# COMPARE COMSERVATION IN CHIMP
# make database for chimp genome
mkdir -p data/chimp_db
makeblastdb -in data/ref_genome/mPanTro3-v2.0.fa -dbtype nucl -out data/chimp_db/chimp_db

# run blastn
blastn -query conserved_junctions.fa \
  -db data/chimp_db/chimp_db \
  -evalue 1e-5 \
  -outfmt 6 \
  -max_target_seqs 1 \
  -out blastn/chimp_blast_results.tsv

# view per base alignment result
blastn -query conserved_junctions.fa -db data/chimp_db/chimp_db -out chimp_detailed_alignment.txt -outfmt 0

# COMPARE CONSERVATION IN MOUSE
# make database for mouse genome
mkdir -p data/mouse_db
makeblastdb -in data/ref_genome/GRCm39.genome.fa -dbtype nucl -out data/mouse_db/mouse_db

# run blastn
blastn -query conserved_junctions.fa \
  -db data/mouse_db/mouse_db \
  -evalue 1e-5 \
  -outfmt 6 \
  -max_target_seqs 1 \
  -out mouse_blast_results.tsv

# view per base alignment result
blastn -query conserved_junctions.fa -db data/mouse_db/mouse_db -out mouse_detailed_alignment.txt -outfmt 0
