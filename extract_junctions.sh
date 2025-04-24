#!/bin/bash

# This script extracts splicing junctions and coverage from sorted BAM files using TieBrush and TieCov.
# It processes multiple samples in parallel to speed up the extraction.
# It assumes that the BAM files are already sorted and indexed.

# default mode
mkdir -p data/default
./tiebrush -o data/default/merged_default.bam data/bam_list.txt
# use tiecov to extract splicing junctions and coverage
./tiecov -j data/default/out.junctions.bed -s data/default/out.sample.bed -c data/default/out.coverage.bedgraph data/default/merged_default.bam

# edge matching mode
mkdir -p data/edge_matching
# enable edge matching mode to preserve non-canonical junctions
./tiebrush -E -o data/edge_matching/merged.bam data/bam_list.txt

# extract junctions and coverage from the merged bam file
./tiecov -j data/edge_matching/out.junctions.bed -s data/edge_matching/out.sample.bed -c data/edge_matching/out.coverage.bedgraph data/edge_matching/merged.bam 

# extract junctions from hisat2 alignment without refernce
# default mode
mkdir -p data/no_ref/default
./tiebrush -o data/no_ref/default/merged_default.bam data/sorted_bam_list_no_ref.txt
# use tiecov to extract splicing junctions and coverage
./tiecov -j data/no_ref/default/out.junctions.bed -s data/no_ref/default/out.sample.bed -c data/no_ref/default/out.coverage.bedgraph data/no_ref/default/merged_default.bam

# edge matching mode
mkdir -p data/no_ref/edge_matching
# enable edge matching mode to preserve non-canonical junctions
./tiebrush -E -o data/no_ref/edge_matching/merged.bam data/sorted_bam_list_no_ref.txt

# extract junctions and coverage from the merged bam file
./tiecov -j data/no_ref/edge_matching/out.junctions.bed -s data/no_ref/edge_matching/out.sample.bed -c data/no_ref/edge_matching/out.coverage.bedgraph data/no_ref/edge_matching/merged.bam 