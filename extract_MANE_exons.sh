#!/bin/bash

# extract exon annotations from genecode v42 annotation
awk -F '\t' '$3 == "exon" && $9 ~ /tag "MANE_Select"/' data/gencode_v42/gencode.human.v42.annotation.gtf > data/mane.v42.gtf