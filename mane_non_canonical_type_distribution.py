import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import os

## This script evaluates the distribution of 10 non-canonical splice pairs identified 
## in MANE annotation (GENCODEv37).
## A box plot is generated to visualize the splice pair dinucleotide vs. count.

plt.rc('font', size=12)          # controls default text sizes
plt.rc('axes', titlesize=16)     # fontsize of the axes title
plt.rc('axes', labelsize=16)    # fontsize of the x and y labels
plt.rc('xtick', labelsize=14)    # fontsize of the tick labels
plt.rc('ytick', labelsize=14)    # fontsize of the tick labels
plt.rc('legend')  # legend fontsize
plt.rc('figure', titlesize=16)  # fontsize of the figure title

def extract_validated_junctions(mane_pairs, em_dir):
  # select junctions that are confirmed with MANE
  df = pd.read_csv(os.path.join(em_dir, "filtered_splice_pair_seqs.txt"), sep="\t")
  df["donor-acceptor"] = df["donor"] + "-" + df["acceptor"]
  df = df[df["donor-acceptor"].isin(mane_pairs)]

  df_selected = df[["donor-acceptor", "count"]]
  fig, ax = plt.subplots()
  sns.boxplot(x=df_selected["donor-acceptor"], y=df_selected["count"])
  ax.set_xlabel("Donor-acceptor dinucleotides")
  ax.set_ylabel("Read count")
  ax.set_title("Edge-matching, no reference" if "no_ref" in em_dir else "Edge-matching, with reference")
  ax.set_xticks(df_selected["donor-acceptor"], df_selected["donor-acceptor"], rotation=45)
  fig.tight_layout()

  return fig


if __name__ == "__main__":
  # read the mane_junctions
  mane_junctions = pd.read_csv("data/gencode_v37/splice_pair_analysis.csv", sep='\t')
  mane_pairs = mane_junctions["donor-acceptor"].drop_duplicates()
  mane_pairs = mane_pairs[~mane_pairs.isin(["GT-AG", "GC-AG", "AT-AC"])]

  fig = extract_validated_junctions(mane_pairs, "data/edge_matching")
  fig.savefig("figures/non_canonical_distribution.png", dpi=300)

  fig = extract_validated_junctions(mane_pairs, "data/no_ref/edge_matching")
  fig.savefig("figures/non_canonical_distribution_no_ref.png", dpi=300)
  plt.show()


