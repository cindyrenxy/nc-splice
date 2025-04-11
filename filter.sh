#!/bin/bash

# samtools view -@ 8 -b -L data/gencode_v37/mane.v37.genes.bed data/default/merged_default.bam -o data/default/filtered_merged_default.bam 
# samtools view -@ 8 -b -L data/gencode_v37/mane.v37.genes.bed data/edge_matching/merged.bam -o data/edge_matching/filtered_merged.bam 

# default mode
./tiecov -j data/default/filtered.out.junctions.bed -s data/default/filtered.out.sample.bed -c data/default/filtered.out.coverage.bedgraph data/default/filtered_merged_default.bam

# edge matching mode
./tiecov -j data/edge_matching/filtered.out.junctions.bed -s data/edge_matching/filtered.out.sample.bed -c data/edge_matching/filtered.out.coverage.bedgraph data/edge_matching/filtered_merged.bam 