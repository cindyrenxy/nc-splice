import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt

def data_processing(file):
  score = pd.read_csv(file, sep='\t', skiprows=1, header=None)
  score.columns = ["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore"]
  score[["junction_id", "type", "coords"]] = score["qseqid"].str.extract(r'(junction\d+)_(\w+)::(.+)')
  selected = score[["junction_id", "type", "coords", "evalue"]]
  selected["type"] = selected["type"].replace({"start": "donor", "end": "acceptor"})
  selected["junction_num"] = selected["junction_id"].str.extract(r'junction\s*(\d+)').astype(int)
  print(selected["junction_num"])
  selected = selected.sort_values(by="junction_num", ascending=True)
  return selected

def plot_conservation(df, ax, title):
  # make sure 'junction_id' is treated as categorical
  df["junction_id"] = df["junction_id"].astype("category")

  sns.barplot(data=df, x="junction_num", y="evalue", hue="type")
  
  # add horizontal line at 1e-50 for very strong match
  ax.axhline(y=1e-40, color='red', linestyle='--', linewidth=1, label='E=1e-40')
  ax.axhline(y=1e-10, color='blue', linestyle=':', linewidth=1, label='E=1e-10')

  ax.set_yscale("log")
  # ax.tick_params(axis='x', rotation=45)
  ax.set_ylabel("E-value (log scale)")
  ax.set_xlabel("Junction Number")
  ax.set_title("BLAST E-values for Donor and Acceptor Sites in " + title)
  ax.legend(title="Site Type")

  return fig, ax

if __name__ == "__main__":
  chimp_result = "data/chimp_blast_results.tsv"
  mouse_result = "data/mouse_blast_results.tsv"

  chimp_selected = data_processing(chimp_result)
  mouse_selected = data_processing(mouse_result)

  fig, ax = plt.subplots(figsize=(12, 6))
  fig, ax = plot_conservation(chimp_selected, ax, "Chimp")
  fig.savefig("figures/chimp_eval.png", dpi=300)

  fig, ax = plt.subplots(figsize=(12, 6))
  fig, ax = plot_conservation(mouse_selected, ax, "Mouse")
  fig.savefig("figures/mouse_eval.png", dpi=300)

  plt.show()