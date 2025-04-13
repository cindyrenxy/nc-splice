from helpers import extract_pair_coordinates, extract_pair_seqs, data_processing, plot
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os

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
  fig1, ax1 = plt.subplots(figsize=(8, 6))
  ax1 = plot(result_v37, ax1, "GENCODE v37")

  # plot gencode v42
  fig2, ax2 = plt.subplots()
  ax2 = plot(result_v42, ax2, "GENCODE v42")
  
  # add a global title
  fig1.suptitle("Splicing Events in MANE Transcripts", fontsize=14, fontweight="bold")
  fig2.suptitle("Splicing Events in MANE Transcripts", fontsize=14, fontweight="bold")

  # adjust layout to prevent overlap
  fig1.tight_layout()
  fig1.savefig("figures/GENCODE_V37.png", dpi=300)

  fig2.tight_layout()
  fig2.savefig("figures/GENCODE_V42.png", dpi=300)
  plt.show()

