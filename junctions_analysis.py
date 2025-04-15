import pandas as pd
import numpy as np
from helpers import plot
import matplotlib.pyplot as plt
import seaborn as sns

## From here I have identified that default mode and edge matching mode yield the same results
## So I will specifically look at the edge matching mode

if __name__ == "__main__":
  # read the sequene information for the junctions identified using edge matching mode
  em = pd.read_csv("data/edge_matching/filtered_splice_pair_seqs.txt", sep='\t')
  em["start"] = em["attribute"].str.extract(r'junction_start\s+"(\d+)"').astype(int)
  em["end"] = em["attribute"].str.extract(r'junction_end\s+"(\d+)"').astype(int)
  em["donor-acceptor"] = em["donor"] + "-" + em["acceptor"]

  # read MANE sequence files
  mane_seq = pd.read_csv("data/gencode_v37/splice_sites.mane.v37.csv", sep='\t')
  mane_seq["donor-acceptor"] = mane_seq["donor"] + "-" + mane_seq["acceptor"]
  mane_seq["transcript_id"] = mane_seq["attribute"].str.extract(r'transcript_id\s+"([^"]+)"')
  mane_seq["donor_start"] = mane_seq["attribute"].str.extract(r'donor_start\s+"(\d+)"').astype(int)
  mane_seq["donor_end"] = mane_seq["attribute"].str.extract(r'donor_end\s+"(\d+)"').astype(int)
  mane_seq["acceptor_start"] = mane_seq["attribute"].str.extract(r'acceptor_start\s+"(\d+)"').astype(int)
  mane_seq["acceptor_end"] = mane_seq["attribute"].str.extract(r'acceptor_end\s+"(\d+)"').astype(int)

  # extract junction start and end coordinates based on the strand
  # if the strand is +, the start is donor_start and end is acceptor_end
  # if the strand is -, the start is acceptor_start and end is donor_end
  mane_seq["start"] = np.where(mane_seq["strand"] == "+", mane_seq["donor_start"], mane_seq["acceptor_end"])

  mane_seq["end"] = np.where(mane_seq["strand"] == "+", mane_seq["acceptor_end"], mane_seq["donor_start"])

  mane_selected = mane_seq[["chrom", "start", "end", "donor-acceptor", "strand", "transcript_id"]]

  # merge the junction sequences with the sample coverage
  em_selected = em[["chrom", "start", "end", "donor-acceptor", "strand", "count"]]
  mane_validated = mane_selected.merge(em_selected, on=["chrom", "start", "end", "donor-acceptor"], how="left", suffixes=("_ref", "_em"))
  mane_validated = mane_validated[mane_validated["count"].notna()]
  
  conserved_non_canonical = mane_validated[~mane_validated["donor-acceptor"].isin(["GT-AG", "GC-AG", "AT-AC"])]
  conserved_non_canonical.to_csv("data/conserved_non_canonical.csv", sep='\t', index=False)

  conserved_selected = conserved_non_canonical[["donor-acceptor", "count"]]
  fig, ax = plt.subplots()
  sns.violinplot(x="donor-acceptor", y="count", data=conserved_selected, inner="point", palette="muted")
  ax.set_xlabel("Splice Pair Type")
  ax.set_ylabel("Read Count")
  ax.set_title("Read Count Distribution per Splice Pair Type")
  ax.set_xticks(conserved_selected["donor-acceptor"], conserved_selected["donor-acceptor"], rotation=45, ha='right')
  fig.tight_layout()
  fig.savefig("figures/conserved_non_canonical_distribution.png", dpi=300)
  plt.show()
