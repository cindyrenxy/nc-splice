#!/bin/bash

# This script aligns RNA-seq reads from Geuvadis cohort to the human reference 
# genome GRch38.p13 using HISAT2 and outputs the results in SAM format. 
# It processes multiple samples in parallel to speed up the alignment.

# HISAT2 index folder
mkdir -p data/hisat2_index_no_ref
index=data/hisat2_index_no_ref/hg38

# make HISAT2 index without a reference annotation
hisat2-build data/gencode_v37/GRCh38.p13.genome.fa $index

# define sample numbers
samples=(23 25 28 30 31 33 34 35 36 37 40 42 44 57 60 66 78)

# input and output directories
input_dir=/opt/ccb/data/Geuvadis/data
output_dir=data/hisat_alignment_no_ref

# create output directory if it doesn't exist
mkdir -p "$output_dir"

# export variables needed in the function
export index input_dir output_dir

# define the alignment function
align_sample() {
    sample=$1
    sample_id="ERR1880${sample}"
    echo "Aligning $sample_id..."
    hisat2 -x "$index" \
        -1 "$input_dir/${sample_id}_1.fastq.gz" \
        -2 "$input_dir/${sample_id}_2.fastq.gz" \
        -S "$output_dir/${sample_id}.sam"
}

export -f align_sample

# run in parallel using GNU parallel (4 jobs in parallel; adjust as needed)
parallel -j 4 align_sample ::: "${samples[@]}"
