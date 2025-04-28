import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import os

## This script visualizes the e-value of BLASTN search results in chimp and mouse.

plt.rc('font', size=12)          # controls default text sizes
plt.rc('axes', titlesize=16)     # fontsize of the axes title
plt.rc('axes', labelsize=16)    # fontsize of the x and y labels
plt.rc('xtick', labelsize=14)    # fontsize of the tick labels
plt.rc('ytick', labelsize=14)    # fontsize of the tick labels
plt.rc('legend')  # legend fontsize
plt.rc('figure', titlesize=16)  # fontsize of the figure title


def data_processing(file):
  score = pd.read_csv(file, sep='\t', skiprows=1, header=None)
  score.columns = ["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore"]
  score[["junction_id", "type", "coords"]] = score["qseqid"].str.extract(r'(junction\d+)_(\w+)::(.+)')
  selected = score[["junction_id", "type", "coords", "evalue"]]
  selected["type"] = selected["type"].replace({"start": "donor", "end": "acceptor"})
  selected["junction_num"] = selected["junction_id"].str.extract(r'junction\s*(\d+)').astype(int)
  selected = selected.sort_values(by="junction_num", ascending=True)
  return selected

def plot_conservation_multi_species(input_dir):
  chimp_result = os.path.join(input_dir, "chimp_blast_results.tsv")
  mouse_result = os.path.join(input_dir, "mouse_blast_results.tsv")

  chimp_selected = data_processing(chimp_result)
  mouse_selected = data_processing(mouse_result)

  chimp_selected["junction_id"] = chimp_selected["junction_id"].astype("category")
  mouse_selected["junction_id"] = mouse_selected["junction_id"].astype("category")

  suffix = "_no_ref" if "no_ref" in em_dir else ""
  subtitle = "Edge-matching mode, no reference" if "no_ref" in em_dir else "Edge-matching mode, with reference"

  # plot for chimp conservation
  fig, ax = plt.subplots(figsize=(12, 6))
  sns.barplot(data=chimp_selected, x="junction_num", y="evalue", hue="type")
  # add horizontal line at 1e-50 for very strong match
  ax.axhline(y=1e-40, color='red', linestyle='--', linewidth=1, label='E=1e-40')
  ax.axhline(y=1e-10, color='blue', linestyle=':', linewidth=1, label='E=1e-10')
  ax.set_yscale("log")
  # ax.tick_params(axis='x', rotation=45)
  ax.set_ylabel("$log_2(E-value)$")
  ax.set_xlabel("Arbitrary junction number")
  fig.suptitle("BLAST e-value for splice site in Chimpanzee")
  ax.set_title(subtitle)
  ax.legend(title="Site Type")
  fig.tight_layout()
  fig.savefig(f"figures/chimp_eval{suffix}.png", dpi=300)

  # plot for mouse conservation
  fig, ax = plt.subplots(figsize=(12, 6))
  sns.barplot(data=mouse_selected, x="junction_num", y="evalue", hue="type")
  ax.axhline(y=1e-40, color='red', linestyle='--', linewidth=1, label='E=1e-40')
  ax.axhline(y=1e-10, color='blue', linestyle=':', linewidth=1, label='E=1e-10')
  ax.set_yscale("log")
  ax.set_ylabel("$log_2(E-value)$")
  ax.set_xlabel("Arbitrary junction number")
  fig.suptitle("BLAST e-value for splice site in Mouse")
  ax.set_title(subtitle)
  ax.legend(title="Site Type")
  fig.tight_layout()
  fig.savefig(f"figures/mouse_eval{suffix}.png", dpi=300)

  plt.show()

if __name__ == "__main__":
  em_dir = "data/blastn/em"
  em_no_ref_dir = "data/blastn/em_no_ref"

  plot_conservation_multi_species(em_dir)
  plot_conservation_multi_species(em_no_ref_dir)