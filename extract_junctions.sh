#!/bin/bash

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
