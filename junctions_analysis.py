import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import os

## This script identifies junctions that are present in both MANE and Geuvadis samples.
## Since default and edge-matching modes yeild the same junctions upon comparison, 
## I will focus on junctions identified using edge-matching mode.

plt.rc('font', size=12)          # controls default text sizes
plt.rc('axes', titlesize=16)     # fontsize of the axes title
plt.rc('axes', labelsize=16)    # fontsize of the x and y labels
plt.rc('xtick', labelsize=14)    # fontsize of the tick labels
plt.rc('ytick', labelsize=14)    # fontsize of the tick labels
plt.rc('legend')  # legend fontsize
plt.rc('figure', titlesize=16)  # fontsize of the figure title

# identify junctions that are present in both MANE and Geuvadis
# plot the splice site dinucleotides vs. count in a violin plot
def process_splice_junction_data(em_dir, mane_file):
  # define the splice sequence pair file path
  em_file = os.path.join(em_dir, "filtered_splice_pair_seqs.txt")

  # read the sequence information for the junctions identified using edge matching mode
  em = pd.read_csv(em_file, sep='\t')
  em["start"] = em["attribute"].str.extract(r'junction_start\s+"(\d+)"').astype(int)
  em["end"] = em["attribute"].str.extract(r'junction_end\s+"(\d+)"').astype(int)
  em["donor-acceptor"] = em["donor"] + "-" + em["acceptor"]

  # read MANE sequence files
  mane_seq = pd.read_csv(mane_file, sep='\t')
  mane_seq["donor-acceptor"] = mane_seq["donor"] + "-" + mane_seq["acceptor"]
  mane_seq["transcript_id"] = mane_seq["attribute"].str.extract(r'transcript_id\s+"([^"]+)"')
  mane_seq["donor_start"] = mane_seq["attribute"].str.extract(r'donor_start\s+"(\d+)"').astype(int)
  mane_seq["donor_end"] = mane_seq["attribute"].str.extract(r'donor_end\s+"(\d+)"').astype(int)
  mane_seq["acceptor_start"] = mane_seq["attribute"].str.extract(r'acceptor_start\s+"(\d+)"').astype(int)
  mane_seq["acceptor_end"] = mane_seq["attribute"].str.extract(r'acceptor_end\s+"(\d+)"').astype(int)

  # extract junction start and end coordinates based on the strand
  mane_seq["start"] = np.where(mane_seq["strand"] == "+", mane_seq["donor_start"], mane_seq["acceptor_end"])
  mane_seq["end"] = np.where(mane_seq["strand"] == "+", mane_seq["acceptor_end"], mane_seq["donor_start"])

  # select relevant columns
  mane_selected = mane_seq[["chrom", "start", "end", "donor-acceptor", "strand", "transcript_id"]]

  # merge the junction sequences with the sample coverage
  em_selected = em[["chrom", "start", "end", "donor-acceptor", "strand", "count"]]
  mane_validated = mane_selected.merge(em_selected, on=["chrom", "start", "end", "donor-acceptor"], how="left", suffixes=("_ref", "_em"))
  mane_validated = mane_validated[mane_validated["count"].notna()]

  # identify conserved non-canonical splice sites
  conserved_non_canonical = mane_validated[~mane_validated["donor-acceptor"].isin(["GT-AG", "GC-AG", "AT-AC"])]
  conserved_non_canonical.to_csv(f"{em_dir}/conserved_non_canonical.csv", sep='\t', index=False)

  # generate the violin plot for conserved non-canonical splice pair types
  conserved_selected = conserved_non_canonical[["donor-acceptor", "count"]]
  fig, ax = plt.subplots()
  sns.violinplot(x="donor-acceptor", y="count", data=conserved_selected, inner="point", palette="muted")
  ax.set_xlabel("Donor-acceptor dinucleotides")
  ax.set_ylabel("Read count")
  ax.set_title("Edge-matching, no reference" if "no_ref" in em_dir else "Edge-matching, with reference")
  ax.set_xticks(range(len(conserved_selected["donor-acceptor"].unique())))
  ax.set_xticklabels(conserved_selected["donor-acceptor"].unique(), rotation=45, ha='right')
  fig.tight_layout()

  # save the plot
  suffix = "_no_ref" if "no_ref" in em_dir else ""
  fig.savefig(f"figures/conserved_non_canonical_distribution{suffix}.png", dpi=300)
  plt.show()

if __name__ == "__main__":
  em_dir = "data/edge_matching"
  em_no_ref_dir = "data/no_ref/edge_matching"
  mane_file = "data/gencode_v37/splice_sites.mane.v37.csv"
  output_dir = "output"

  process_splice_junction_data(em_dir, mane_file)
  process_splice_junction_data(em_no_ref_dir, mane_file)
