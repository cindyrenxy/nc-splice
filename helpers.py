import pandas as pd
import numpy as np
from Bio import SeqIO
from Bio.Seq import Seq
import matplotlib.pyplot as plt

def extract_pair_coordinates(file):
  df = pd.read_csv(file, sep='\t', header=None)
  df.columns = ["seqname", "source", "feature", "start", "end", "score", "strand", "frame", "attribute"]

  # extract transcript_id
  df.drop(columns=["source", "feature", "score", "frame"])
  df["transcript_id"] = df["attribute"].str.extract(r'transcript_id "(.*?)";')

  # extract next exon information
  df = df.sort_values(by=["transcript_id", "start"])
  df["next_transcript_id"] = df["transcript_id"].shift(-1)
  df["next_start"] = df["start"].shift(-1)

  # extract splice donor and acceptor pairs by tracking the start coordinate of each donor-acceptor pair
  df["donor_start"] = np.where(df["transcript_id"] != df["next_transcript_id"], np.nan, df["end"] + 1)
  df["acceptor_start"] = np.where(df["transcript_id"] != df["next_transcript_id"], np.nan, df["next_start"] - 2)

  # swap donor-acceptor start coordinates if on the reverse strand
  mask = df["strand"] == "-"
  df.loc[mask, ["donor_start", "acceptor_start"]] = df.loc[mask, ["acceptor_start", "donor_start"]].values

  # add donor and acceptor end coordinates, exclusive
  df["donor_end"] = np.where(df["donor_start"].isna(), np.nan, df["donor_start"] + 2) # use exclusive end coordiante
  df["acceptor_end"] = np.where(df["acceptor_start"].isna(), np.nan, df["acceptor_start"] + 2) # use exlusive end coordinate

  # extract splice pairs
  splice_pairs = df[["seqname", "strand", "donor_start", "donor_end", "acceptor_start", "acceptor_end", "transcript_id"]]
  splice_pairs = splice_pairs.dropna(subset=["donor_start", "acceptor_start", "donor_end", "acceptor_end"])
  splice_pairs[["donor_start", "donor_end", "acceptor_start", "acceptor_end"]] = splice_pairs[["donor_start", "donor_end", "acceptor_start", "acceptor_end"]].astype("int") # convert coordinates to int
  splice_pairs.sort_values(by=["seqname", "donor_start", "acceptor_start"], inplace=True) # sort splice pairs

  return splice_pairs

def extract_pair_seqs(files):
  coords, ref, output = files
  # load reference genome into a dictionary
  ref_genome = SeqIO.to_dict(SeqIO.parse(ref, "fasta"))

  # read donor-acceptor coordinates and extract sequences
  with open(coords) as f, open(output, "w") as out_f:
    next(f) # skip the header line
    out_f.write("chrom\tstrand\tdonor\tacceptor\tattribute\n")
    for line in f:
      chrom, strand, donor_start, donor_end, acceptor_start, acceptor_end, transcript_id = line.strip().split("\t")
      
      # convert to 0 index
      donor_start, donor_end, acceptor_start, acceptor_end = int(donor_start)-1, int(donor_end)-1, int(acceptor_start)-1, int(acceptor_end)-1
      
      donor_seq = ref_genome[chrom].seq[donor_start:donor_end]
      acceptor_seq = ref_genome[chrom].seq[acceptor_start:acceptor_end]

      if strand == '-':
        donor_seq, acceptor_seq = donor_seq.reverse_complement(), acceptor_seq.reverse_complement()
      
      attribute = f"transcript_id \"{transcript_id}\"; donor_start \"{donor_start}\"; donor_end \"{donor_end}\"; acceptor_start \"{acceptor_start}\"; acceptor_end \"{acceptor_end}\""
      out_f.write(f"{chrom}\t{strand}\t{donor_seq}\t{acceptor_seq}\t{attribute}\n")

def data_processing(file):
  df = pd.read_csv(file, sep='\t') # read splice pairs
  df.drop(columns=["attribute"])
  df["donor-acceptor"] = df["donor"] + "-" + df["acceptor"]

  result = df["donor-acceptor"].value_counts().reset_index() # convert result to a new dataframe
  result.columns = ["donor-acceptor", "count"]
  result["freq"] = result["count"] / result["count"].sum() * 100 # calculate the frequency in %

  return result

def plot(result, ax, title):
  canonical_pairs = ["GT-AG", "GC-AG", "AT-AC"] # define canonical pairs

  # define colors
  colors = ['tab:orange' if pair in canonical_pairs else 'tab:blue' for pair in result["donor-acceptor"]]

  # define legend handles
  legend_labels = ['Canonical', 'Non-canonical']
  legend_colors = ['tab:orange', 'tab:blue']
  handles = [plt.Rectangle((0, 0), 1, 1, color=color) for color in legend_colors]

  # plot
  bars = ax.bar(result["donor-acceptor"], result["freq"], color=colors)
  labels = [f"{x:.3f}%" if x >= 0.01 else "<.01%" for x in result["freq"]]
  ax.bar_label(bars, labels=labels, label_type="edge", fontsize=8)#, fmt='%.3f%%')
  ax.set_title(title)

  # format axes
  ax.set_xlabel("Donor-Acceptor Pair")
  ax.set_ylabel("Frequency")
  ax.set_yscale('log')  # log scale for better visualization
  ax.tick_params(axis='x', rotation=45)  # rotate x-axis labels for readability

  # add legend
  ax.legend(handles, legend_labels, title="Splice Type", loc="best")

  # # add grid lines
  # ax.grid(True)
  # ax.set_axisbelow(True)  # grid lines below the bars

  return ax