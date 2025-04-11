import pandas as pd
import matplotlib.pyplot as plt
import os
import matplotlib.pyplot as plt
from Bio import SeqIO
from helpers import plot

def extract_pair_seqs(files):
  coords, ref, output = files
  # load reference genome into a dictionary
  ref_genome = SeqIO.to_dict(SeqIO.parse(ref, "fasta"))

  # read donor-acceptor coordinates and extract sequences
  with open(coords) as f, open(output, "w") as out_f:
    next(f) # skip the header line
    out_f.write("chrom\tstrand\tdonor\tacceptor\tcount\tattribute\n")
    for line in f:
      chrom, donor_start, acceptor_end, id, count, strand = line.strip().split("\t")
      donor_start, acceptor_end, count = int(donor_start), int(acceptor_end), int(count)
      
      donor_seq = ref_genome[chrom].seq[donor_start: donor_start+2]
      acceptor_seq = ref_genome[chrom].seq[acceptor_end-1: acceptor_end+1]

      # handle reverse strand
      if strand == '+':
        donor_seq = ref_genome[chrom].seq[donor_start:donor_start+2]
        acceptor_seq = ref_genome[chrom].seq[acceptor_end-2:acceptor_end]
      else:
        # reverse strand: extract the reverse complement of corresponding positions
        donor_seq = ref_genome[chrom].seq[acceptor_end-2:acceptor_end].reverse_complement()
        acceptor_seq = ref_genome[chrom].seq[donor_start:donor_start+2].reverse_complement()
      
      attribute = f"junction_id \"{id}\"; junction_start \"{donor_start}\"; junction_end \"{acceptor_end}\""
      out_f.write(f"{chrom}\t{strand}\t{donor_seq}\t{acceptor_seq}\t{count}\t{attribute}\n")

def data_processing(file):
  df = pd.read_csv(file, sep='\t') # read splice pairs
  df["count"] = pd.to_numeric(df["count"], errors='coerce') # convert count to numeric
  df.drop(columns=["attribute"])
  df["donor-acceptor"] = df["donor"] + "-" + df["acceptor"]

  # filter out donor-acceptor pairs with count less than 5
  df = df[df["count"] >= 5]

  # group by donor-acceptor pairs and sum the counts
  result = result = df.groupby("donor-acceptor")["count"].sum().reset_index()
  result.columns = ["donor-acceptor", "count"]
  result = result.sort_values(by="count", ascending=False) # sort by count
  result["freq"] = result["count"] / result["count"].sum() * 100 # calculate the frequency

  return result

if __name__ == "__main__":
  # if not (os.path.exists("data/default/splice_pair_analysis.csv") and os.path.exists("data/edge_matching/splice_pair_analysis.csv")):
  #   # default and edge matching files
  #   default_cov_files = ["data/default/out.junctions.bed", "data/gencode_v37/GRCh38.p13.genome.fa", "data/default/splice_pair_seqs.txt"]
  #   em_cov_files = ["data/edge_matching/out.junctions.bed", "data/gencode_v37/GRCh38.p13.genome.fa", "data/edge_matching/splice_pair_seqs.txt"]

  #   # extract donor-acceptor sequences
  #   extract_pair_seqs(default_cov_files)
  #   extract_pair_seqs(em_cov_files)

  #   default_result = data_processing("data/default/splice_pair_seqs.txt")
  #   em_result = data_processing("data/edge_matching/splice_pair_seqs.txt")

  #   default_result.to_csv("data/default/splice_pair_analysis.csv", sep='\t', index=False)
  #   em_result.to_csv("data/edge_matching/splice_pair_analysis.csv", sep='\t', index=False)
  # else:
  #   default_result = pd.read_csv("data/default/splice_pair_analysis.csv", sep='\t')
  #   em_result = pd.read_csv("data/edge_matching/splice_pair_analysis.csv", sep='\t')

  if not (os.path.exists("data/default/filtered_splice_pair_analysis.csv") and os.path.exists("data/edge_matching/filtered_splice_pair_analysis.csv")):
    # default and edge matching files
    default_cov_files = ["data/default/filtered.out.junctions.bed", "data/gencode_v37/GRCh38.p13.genome.fa", "data/default/filtered_splice_pair_seqs.txt"]
    em_cov_files = ["data/edge_matching/filtered.out.junctions.bed", "data/gencode_v37/GRCh38.p13.genome.fa", "data/edge_matching/filtered_splice_pair_seqs.txt"]

    # extract donor-acceptor sequences
    extract_pair_seqs(default_cov_files)
    extract_pair_seqs(em_cov_files)

    default_result = data_processing("data/default/filtered_splice_pair_seqs.txt")
    em_result = data_processing("data/edge_matching/filtered_splice_pair_seqs.txt")

    default_result.to_csv("data/default/filtered_splice_pair_analysis.csv", sep='\t', index=False)
    em_result.to_csv("data/edge_matching/filtered_splice_pair_analysis.csv", sep='\t', index=False)
  else:
    default_result = pd.read_csv("data/default/filtered_splice_pair_analysis.csv", sep='\t')
    em_result = pd.read_csv("data/edge_matching/filtered_splice_pair_analysis.csv", sep='\t')

  default_top13 = default_result.head(13)
  em_top13 = em_result.head(13)
  # plot the results
  fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6), sharey=True)
  ax1 = plot(default_top13, ax1, "Tiecov Default Mode")
  ax2 = plot(em_top13, ax2, "Tiecov Edge Matching Mode")
  
  # add a global title
  fig.suptitle("Splicing Events in RNA-seq data", fontsize=14, fontweight="bold")

  # adjust layout to prevent overlap
  fig.tight_layout(rect=[0, 0, 1, 0.95])  # leaves space for the legend and title
  fig.savefig('figures/filtered_sample_analysis.png', dpi=300)
  plt.show()