import pandas as pd
import matplotlib
matplotlib.use('Agg')  # Use Agg backend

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
            chrom, donor_end, acceptor_start, id, count, strand = line.strip().split("\t")
            
            # convert to 0 index
            donor_end, acceptor_start = int(donor_end)-1, int(acceptor_start)-1
            
            donor_seq = ref_genome[chrom].seq[donor_end-1:donor_end+1]
            acceptor_seq = ref_genome[chrom].seq[acceptor_start:acceptor_start+2]

            # handle reverse strand
            if strand == '-':
                donor_seq, acceptor_seq = acceptor_seq.reverse_complement(), donor_seq.reverse_complement()
            
            attribute = f"junction_id \"{id}\"; junction_start \"{donor_end}\"; junction_end \"{acceptor_start}\""
            out_f.write(f"{chrom}\t{strand}\t{donor_seq}\t{acceptor_seq}\t{count}\t{attribute}\n")

def data_processing(file):
  df = pd.read_csv(file, sep='\t') # read splice pairs
  df["count"] = pd.to_numeric(df["count"], errors='coerce') # convert count to numeric
  df.drop(columns=["attribute"])
  df["donor-acceptor"] = df["donor"] + "-" + df["acceptor"]

  result = result = df.groupby("donor-acceptor")["count"].sum().reset_index()
  result.columns = ["donor-acceptor", "count"]
  result["freq"] = result["count"] / result["count"].sum() # calculate the frequency

  return result

if __name__ == "__main__":
  # default and edge matching files
  default_cov_files = ["data/default/out.junctions.bed", "data/gencode_v37/GRCh38.p13.genome.fa", "data/default/splice_pair_seqs.txt"]
  em_cov_files = ["data/edge_matching/out.junctions.bed", "data/gencode_v37/GRCh38.p13.genome.fa", "data/edge_matching/splice_pair_seqs.txt"]

  # extract donor-acceptor sequences
  extract_pair_seqs(default_cov_files)
  extract_pair_seqs(em_cov_files)

  default_result = data_processing("data/default/splice_pair_seqs.txt")
  em_result = data_processing("data/edge_matching/splice_pair_seqs.txt")

  default_result.to_csv("data/default/splice_pair_analysis.csv", sep='\t', index=False)
  em_result.to_csv("data/edge_matching/splice_pair_analysis.csv", sep='\t', index=False)

  # plot the results
  # create subplots
  fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6), sharey=True)
  ax1 = plot(default_result, ax1, "Tiecov Default Tiecov")
  ax2 = plot(em_result, ax2, "Tiecov Edge Matching Mode")
  
  # add a global title
  fig.suptitle("Splicing Events in RNA-seq data", fontsize=14, fontweight="bold")

  # adjust layout to prevent overlap
  plt.tight_layout(rect=[0, 0, 1, 0.95])  # leaves space for the legend and title
  plt.savefig('plot.png')

