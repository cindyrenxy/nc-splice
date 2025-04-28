from helpers import extract_pair_coordinates, extract_pair_seqs, data_processing, plot
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os

## This script plot extracted the donor-acceptor dinucleotide sequences 
## from MANE_Select annotation from GENCODE Human Release.
## Ouptut: Histogram showing the frequency of donor-acceptor pairs.

# plot setting
plt.rc('font', size=12)          # controls default text sizes
plt.rc('axes', titlesize=16)     # fontsize of the axes title
plt.rc('axes', labelsize=16)    # fontsize of the x and y labels
plt.rc('xtick', labelsize=14)    # fontsize of the tick labels
plt.rc('ytick', labelsize=14)    # fontsize of the tick labels
plt.rc('legend')  # legend fontsize
plt.rc('figure', titlesize=16)  # fontsize of the figure title

if __name__ == "__main__":
  if not (os.path.exists("data/gencode_v37/splice_pair_analysis.csv") and os.path.exists("data/gencode_v42/splice_pair_analysis.csv")):
    # GTF annotation file paths for MANE exons
    gencode_v37_annotations = "data/gencode_v37/mane.v37.gtf"
    gencode_v42_annotations = "data/gencode_v42/mane.v42.gtf"

    # extract donor-acceptor coordinates
    v37_intron_coords = extract_pair_coordinates(gencode_v37_annotations)
    v42_intron_coords = extract_pair_coordinates(gencode_v42_annotations)

    # write donor-acceptor coordiantes
    v37_intron_coords.to_csv("data/gencode_v37/splice_coords.mane.v37.bed", sep='\t', index=False)
    v42_intron_coords.to_csv("data/gencode_v42/splice_coords.mane.v42.bed", sep='\t', index=False)

    # input file paths formmatting as [splice_coords.bed, ref.fa, output.csv]
    gencode_v37 = ["data/gencode_v37/splice_coords.mane.v37.bed", "data/gencode_v37/GRCh38.p13.genome.fa", "data/gencode_v37/splice_sites.mane.v37.csv"]
    genecode_v42 = ["data/gencode_v42/splice_coords.mane.v42.bed", "data/gencode_v42/GRCh38.p13.genome.fa", "data/gencode_v42/splice_sites.mane.v42.csv"]

    extract_pair_seqs(gencode_v37)
    extract_pair_seqs(genecode_v42)

    result_v37 = data_processing("data/gencode_v37/splice_sites.mane.v37.csv")
    result_v42 = data_processing("data/gencode_v42/splice_sites.mane.v42.csv")

    # save the results
    result_v37.to_csv("data/gencode_v37/splice_pair_analysis.csv", sep='\t', index=False)
    result_v42.to_csv("data/gencode_v42/splice_pair_analysis.csv", sep='\t', index=False)
  else:
    result_v37 = pd.read_csv("data/gencode_v37/splice_pair_analysis.csv", sep='\t')
    result_v42 = pd.read_csv("data/gencode_v42/splice_pair_analysis.csv", sep='\t')
  
  # plot gencode v37
  fig1, ax1 = plt.subplots()
  ax1 = plot(result_v37, ax1, "GENCODE Human Release 37")

  # plot gencode v42
  fig2, ax2 = plt.subplots()
  ax2 = plot(result_v42, ax2, "GENCODE Human Release 42")

  # adjust layout to prevent overlap
  fig1.tight_layout()
  fig1.savefig("figures/GENCODE_V37.png", dpi=300)

  fig2.tight_layout()
  fig2.savefig("figures/GENCODE_V42.png", dpi=300)
  plt.show()
