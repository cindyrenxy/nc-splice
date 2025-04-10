#!/bin/bash

# extract exon annotations from genecode v42 annotation
awk -F '\t' '$3 == "exon" && $9 ~ /tag "MANE_Select"/' data/gencode_v37/gencode.v37.annotation.gtf > data/gencode_v37/mane.v37.gtf

# extract exon annotations from genecode v42 annotation
awk -F '\t' '$3 == "exon" && $9 ~ /tag "MANE_Select"/' data/gencode_v42/gencode.human.v42.annotation.gtf > data/gencode_v42/mane.v42.gtf

# # extract exon annotations from gencode v47 annotation
# awk -F '\t' '$3 == "exon" && $9 ~ /tag "MANE_Select"/' data/gencode_v47/gencode.v47.annotation.gtf > data/gencode_v47/mane.v47.gtf