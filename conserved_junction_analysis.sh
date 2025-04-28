#!/bin/bash

genome_fasta="data/gencode_v37/GRCh38.p13.genome.fa"

# # get the sequence (+/- 50 bp from the donor and acceptor site)
# bedtools getfasta -fi $genome_fasta \
#   -bed data/conserved_jucntions.bed \
#   -fo conserved_junctions.fa -name

# COMPARE COMSERVATION IN CHIMP
# make database for chimp genome
# mkdir -p data/chimp_db
# makeblastdb -in data/ref_genome/mPanTro3-v2.0.fa -dbtype nucl -out data/chimp_db/chimp_db

# make database for chimp genome if not present
if [ -z "$(ls -A data/chimp_db 2>/dev/null)" ]; then
  echo "Database for chimp not found. Creating database..."
  mkdir -p "data/chimp_db"
  makeblastdb -in data/ref_genome/mPanTro3-v2.0.fa -dbtype nucl -out data/chimp_db/chimp_db
else
  echo "Database for chimp already exists. Skipping makeblastdb."
fi

# make database for mouse genome if not present
if [ -z "$(ls -A data/mouse_db 2>/dev/null)" ]; then
  echo "Database for mouse not found. Creating database..."
  mkdir -p "data/mouse_db"
  makeblastdb -in data/ref_genome/GRCm39.genome.fa -dbtype nucl -out data/mouse_db/mouse_db
else
  echo "Database for mouse already exists. Skipping makeblastdb."
fi


# # run blastn
# blastn -query conserved_junctions.fa \
#   -db data/chimp_db/chimp_db \
#   -evalue 1e-5 \
#   -outfmt 6 \
#   -max_target_seqs 1 \
#   -out blastn/chimp_blast_results.tsv

# # view per base alignment result
# blastn -query conserved_junctions.fa -db data/chimp_db/chimp_db -out chimp_detailed_alignment.txt -outfmt 0

# # COMPARE CONSERVATION IN MOUSE
# # make database for mouse genome
# mkdir -p data/mouse_db
# makeblastdb -in data/ref_genome/GRCm39.genome.fa -dbtype nucl -out data/mouse_db/mouse_db

# # run blastn
# blastn -query conserved_junctions.fa \
#   -db data/mouse_db/mouse_db \
#   -evalue 1e-5 \
#   -outfmt 6 \
#   -max_target_seqs 1 \
#   -out mouse_blast_results.tsv

# # view per base alignment result
# blastn -query conserved_junctions.fa -db data/mouse_db/mouse_db -out mouse_detailed_alignment.txt -outfmt 0


run_blast_comparison() {
  local input_dir=$1 # path to junctions bed file directory
  local output_dir=$2 # output directory name

  # get the sequence (+/- 50 bp from the donor and acceptor site)
  bedtools getfasta -fi "$genome_fasta" \
    -bed "${input_dir}/conserved_jucntions.bed" \
    -fo "${input_dir}/conserved_junctions.fa" -name

  mkdir -p "data/blastn/${output_dir}" # make a directory for blastn output

  # run blastn against chimp genome
  blastn -query "${input_dir}/conserved_junctions.fa" \
    -db data/chimp_db/chimp_db \
    -evalue 1e-5 \
    -outfmt 6 \
    -max_target_seqs 1 \
    -out "data/blastn/${output_dir}/chimp_blast_results.tsv"
  
  # view per base alignment result
  blastn -query "${input_dir}/conserved_junctions.fa" \
    -db data/chimp_db/chimp_db \
    -out "data/blastn/${output_dir}/chimp_detailed_alignment.txt" \
    -outfmt 0

  echo "Finished BLASTN for chimp!"

  # run blastn against mouse genome
  blastn -query "${input_dir}/conserved_junctions.fa" \
  -db data/mouse_db/mouse_db \
  -evalue 1e-5 \
  -outfmt 6 \
  -max_target_seqs 1 \
  -out "data/blastn/${output_dir}/mouse_blast_results.tsv"

  # view per base alignment result
  blastn -query "${input_dir}/conserved_junctions.fa" \
    -db data/mouse_db/mouse_db \
    -out "data/blastn/${output_dir}/mouse_detailed_alignment.txt" \
    -outfmt 0
  
  echo "Finished BLASTN for mouse!"
}

# =====================
# MAIN
# =====================

# Chimp comparison
run_blast_comparison "data/edge_matching" "em"
run_blast_comparison "data/no_ref/edge_matching" "em_no_ref"