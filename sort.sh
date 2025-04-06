#!/bin/bash

input_dir="data/hisat_alignment"
output_dir="data/sorted_bam"
mkdir -p "$output_dir"

# define a function to sort a single .sam file
sort_sam() {
    sam_file="$1"
    filename=$(basename "$sam_file")
    prefix="${filename%.sam}"
    bam_file="$output_dir/${prefix}.sorted.bam"

    echo "Sorting $filename -> $(basename "$bam_file")"
    samtools sort -o "$bam_file" "$sam_file"
}

export -f sort_sam  # Export function so GNU parallel can use it
export output_dir   # Export variable so function can access it

# Use GNU parallel to run sort_sam for each .sam file in parallel (e.g. 4 at a time)
find "$input_dir" -name "*.sam" | parallel -j 4 sort_sam
