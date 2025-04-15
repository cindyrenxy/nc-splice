#!/bin/bash

awk -F '\t' '{print $4, $6}' OFS='\t' "data/conserved_non_canonical.csv" > "data/mane_validated_transcripts.csv"