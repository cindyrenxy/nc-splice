import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt

## From here I have identified that default mode and edge matching mode yield the same results
## So I will specifically look at the edge matching mode

# read the mane_junctions
mane_junctions = pd.read_csv("data/gencode_v37/splice_pair_analysis.csv", sep='\t')
mane_pairs = mane_junctions["donor-acceptor"].drop_duplicates()
mane_pairs = mane_pairs[~mane_pairs.isin(["GT-AG", "GC-AG", "AT-AC"])]

# select junctions that are confirmed with MANE
df = pd.read_csv("data/edge_matching/filtered_splice_pair_seqs.txt", sep="\t")
df["donor-acceptor"] = df["donor"] + "-" + df["acceptor"]
df = df[df["donor-acceptor"].isin(mane_pairs)]

df_selected = df[["donor-acceptor", "count"]]
print(df_selected["donor-acceptor"].drop_duplicates())
df_selected.to_csv("test.csv", sep='\t', index=False)
fig, ax = plt.subplots()
# sns.violinplot(data=df_selected, x="donor-acceptor", y="count", inner="box")
sns.boxplot(x=df_selected["donor-acceptor"], y=df_selected["count"])
ax.set_xlabel("Splice Pair Type")
ax.set_ylabel("Read Count")
ax.set_title("Read Count Distribution per MANE Splice Pair Type")
ax.set_xticks(df_selected["donor-acceptor"], df_selected["donor-acceptor"], rotation=45)
fig.tight_layout()

fig.savefig("figures/non_canonical_distribution.png", dpi=300)
plt.show()


