import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

file = "splice_sites.mane.v42.csv"

df = pd.read_csv(file, sep='\t') # read splice pairs
df.drop(columns=["attribute"])
df["donor-acceptor"] = df["donor"] + "-" + df["acceptor"]

result = df["donor-acceptor"].value_counts()
splice_pairs = result.index.tolist()
counts = result.values.tolist()

# define canonical pairs
canonical_pairs = ["GT-AG", "GC-AG", "AT-AG"]

# plot the occurences of identified donor-acceptor pairs
fig, ax = plt.subplots(figsize=(12, 6))
colors = ['red' if pair in canonical_pairs else 'blue' for pair in splice_pairs] # define colors
bars = ax.bar(splice_pairs, counts, color=colors) # create bars for each pair

# add legend
legend_labels = ['canonical', 'non-canonical']
legend_colors = ['red', 'blue']
handles = [plt.Rectangle((0, 0), 1, 1, color=color) for color in legend_colors]

# label the graph
ax.set_xlabel("donor-acceptor pair", fontsize=12)
ax.set_ylabel("number of cccurrences", fontsize=12)
ax.set_title("Splicing events in MANE transcripts", fontsize=14)
ax.legend(handles, legend_labels)
plt.xticks(rotation=45)
ax.set_yscale('log')

plt.show()
