#!/bin/bash

# This script extracts splicing junctions and coverage from sorted BAM files using TieBrush and TieCov.
# It processes multiple samples in parallel to speed up the extraction.
# It assumes that the BAM files are already sorted and indexed.

#####################################################
############  ALIGNMENT WITH REFERENCE   ############
#####################################################
##  default mode, alignment with reference annotation
mkdir -p data/default
./tiebrush -o data/default/merged_default.bam data/bam_list.txt

# filter the BAM file to genes annotated in MANE
samtools view -@ 8 -b -L data/gencode_v37/mane.v37.genes.bed \
  data/default/merged_default.bam \
  -o data/default/filtered_merged_default.bam 

# extract junctions using tiecov
./tiecov -j data/default/filtered.out.junctions.bed \
  -s data/default/filtered.out.sample.bed \
  -c data/default/filtered.out.coverage.bedgraph \
  data/default/filtered_merged_default.bam

## edge matching mode, alignment with reference annotation
mkdir -p data/edge_matching
# enable edge matching mode to preserve non-canonical junctions
./tiebrush -E -o data/edge_matching/merged.bam data/bam_list.txt

samtools view -@ 8 -b -L data/gencode_v37/mane.v37.genes.bed \
  data/edge_matching/merged.bam \
  -o data/edge_matching/filtered_merged.bam 

# extract junctions and coverage from the merged bam file
./tiecov -j data/edge_matching/out.junctions.bed \
  -s data/edge_matching/out.sample.bed \
  -c data/edge_matching/out.coverage.bedgraph \
  data/edge_matching/merged.bam 

# extract junctions and coverage from filtered BAM file
./tiecov -j data/edge_matching/filtered.out.junctions.bed \
  -s data/edge_matching/filtered.out.sample.bed \
  -c data/edge_matching/filtered.out.coverage.bedgraph \
  data/edge_matching/filtered_merged.bam 


########################################################
############  ALIGNMENT WITHOUT REFERENCE   ############
########################################################
# default mode
mkdir -p data/no_ref/default
./tiebrush -o data/no_ref/default/merged_default.bam data/sorted_bam_list_no_ref.txt

samtools view -@ 8 -b -L data/gencode_v37/mane.v37.genes.bed data/no_ref/default/merged_default.bam -o data/no_ref/default/filtered_merged_default.bam 

./tiecov -j data/no_ref/default/filtered.out.junctions.bed \
  -s data/no_ref/default/filtered.out.sample.bed \
  -c data/no_ref/default/filtered.out.coverage.bedgraph \
  data/no_ref/default/filtered_merged_default.bam

# ./tiecov -j data/no_ref/default/out.junctions.bed \
#   -s data/no_ref/default/out.sample.bed \
#   -c data/no_ref/default/out.coverage.bedgraph \
#   data/no_ref/default/merged_default.bam


# edge matching mode
mkdir -p data/no_ref/edge_matching
# enable edge matching mode to preserve non-canonical junctions
./tiebrush -E -o data/no_ref/edge_matching/merged.bam data/sorted_bam_list_no_ref.txt

samtools view -@ 8 -b -L data/gencode_v37/mane.v37.genes.bed data/no_ref/edge_matching/merged.bam -o data/no_ref/edge_matching/filtered_merged.bam 

./tiecov -j data/no_ref/edge_matching/filtered.out.junctions.bed \
  -s data/no_ref/edge_matching/filtered.out.sample.bed \
  -c data/no_ref/edge_matching/filtered.out.coverage.bedgraph \
  data/no_ref/edge_matching/filtered_merged.bam 

# extract junctions and coverage from the merged bam file
# ./tiecov -j data/no_ref/edge_matching/out.junctions.bed \
#   -s data/no_ref/edge_matching/out.sample.bed \
#   -c data/no_ref/edge_matching/out.coverage.bedgraph \
#   data/no_ref/edge_matching/merged.bam 