import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

def data_processing(file):
  df = pd.read_csv(file, sep='\t') # read splice pairs
  df.drop(columns=["attribute"])
  df["donor-acceptor"] = df["donor"] + "-" + df["acceptor"]

  result = df["donor-acceptor"].value_counts().reset_index() # convert result to a new dataframe
  result.columns = ["donor-acceptor", "count"]
  result["freq"] = result["count"] / result["count"].sum() # calculate the frequency

  return result

result_v42 = data_processing("data/gencode_v42/splice_sites.mane.v42.csv")
result_v47 = data_processing("data/gencode_v47/splice_sites.mane.v47.csv")

# save the results
result_v42.to_csv("data/gencode_v42/splice_pair_analysis.csv", sep='\t', index=False)
result_v47.to_csv("data/gencode_v47/splice_pair_analysis.csv", sep='\t', index=False)

# define canonical pairs
canonical_pairs = ["GT-AG", "GC-AG", "AT-AG"]

# create subplots
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6), sharey=True)

# define colors for v42 and v47 separately
colors_v42 = ['tab:orange' if pair in canonical_pairs else 'tab:blue' for pair in result_v42["donor-acceptor"]]
colors_v47 = ['tab:orange' if pair in canonical_pairs else 'tab:blue' for pair in result_v47["donor-acceptor"]]

# define legend handles
legend_labels = ['Canonical', 'Non-canonical']
legend_colors = ['tab:orange', 'tab:blue']
handles = [plt.Rectangle((0, 0), 1, 1, color=color) for color in legend_colors]

# plot GENCODE v42
bars_v42 = ax1.bar(result_v42["donor-acceptor"], result_v42["count"], color=colors_v42)
ax1.bar_label(bars_v42, label=result_v42["count"], label_type="edge")
ax1.set_title("GENCODE v42", fontsize=12)

# plot GENCODE v47
bars_v47 = ax2.bar(result_v47["donor-acceptor"], result_v47["count"], color=colors_v47)
ax2.bar_label(bars_v47, label=result_v47["count"], label_type="edge")
ax2.set_title("GENCODE v47", fontsize=12)

# format axes
for ax in [ax1, ax2]:
  ax.set_xlabel("Donor-Acceptor Pair", fontsize=12)
  ax.set_ylabel("Number of Occurrences", fontsize=12)
  ax.set_yscale('log')  # log scale for better visualization
  ax.tick_params(axis='x', rotation=45)  # rotate x-axis labels for readability

# add a single legend to the figure at the top
fig.legend(handles, legend_labels, loc="upper center", bbox_to_anchor=(0.5, 0.93), ncol=2, fontsize=12)

# add a global title
fig.suptitle("Splicing Events in MANE Transcripts", fontsize=14, fontweight="bold")

# adjust layout to prevent overlap
plt.tight_layout(rect=[0, 0, 1, 0.95])  # leaves space for the legend and title
plt.show()