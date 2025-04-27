import pandas as pd
import matplotlib.pyplot as plt
import os
import matplotlib.pyplot as plt
from Bio import SeqIO
from helpers import plot
import seaborn as sns
from matplotlib.colors import LogNorm, Normalize

# plt.style.use("~/.matplotlib/physrev.mplstyle")

plt.rc('font', size=12)          # controls default text sizes
plt.rc('axes', titlesize=16)     # fontsize of the axes title
plt.rc('axes', labelsize=16)    # fontsize of the x and y labels
plt.rc('xtick', labelsize=14)    # fontsize of the tick labels
plt.rc('ytick', labelsize=14)    # fontsize of the tick labels
plt.rc('legend')    # legend fontsize
plt.rc('figure', titlesize=16)  # fontsize of the figure title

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
      
      # filter junctions supported by >= 100 reads
      if count >= 100: 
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
      else: 
        # skip the donor-acceptor pairs with count less than 100
        continue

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

def heatmap(data, title):
  heatmap_data = data.pivot(index='donor', columns='acceptor', values='freq')
  # make the heatmap
  fig, ax = plt.subplots()
  sns.heatmap(heatmap_data, cmap="YlGnBu", norm=LogNorm(), square=True)
  ax.tick_params(axis='y', rotation=0) # set y axis ticks to be horizontal
  ax.set_title(title)
  ax.set_ylabel("Donor Dinucleotide")
  ax.set_xlabel("Acceptor Dinucleotide")
  # fig.suptitle("Splicing Events in RNA-seq data", fontweight="bold")
  fig.tight_layout()

  return fig

# extract the donor-acceptor sequence using Tiecov junction coordinates
def read_analysis_result(default_dir, em_dir):
  ref = "data/gencode_v37/GRCh38.p13.genome.fa"
  if not (os.path.exists(os.path.join(default_dir, "filtered_splice_pair_analysis.csv")) and os.path.exists(os.path.join(em_dir, "filtered_splice_pair_analysis.csv"))):
    # default and edge matching files
    default_cov_files = [os.path.join(default_dir, "filtered.out.junctions.bed"), ref, os.path.join(default_dir, "filtered_splice_pair_seqs.txt")]
    em_cov_files = [os.path.join(em_dir, "filtered.out.junctions.bed"), ref, os.path.join(em_dir, "filtered_splice_pair_seqs.txt")]

    # extract donor-acceptor sequences
    extract_pair_seqs(default_cov_files)
    extract_pair_seqs(em_cov_files)

    default_result = data_processing(os.path.join(em_dir, "filtered_splice_pair_seqs.txt"))
    em_result = data_processing(os.path.join(em_dir, "filtered_splice_pair_seqs.txt"))

    default_result.to_csv(os.path.join(default_dir, "filtered_splice_pair_analysis.csv"), sep='\t', index=False)
    em_result.to_csv(os.path.join(em_dir, "filtered_splice_pair_analysis.csv"), sep='\t', index=False)
  else:
    default_result = pd.read_csv(os.path.join(default_dir, "filtered_splice_pair_analysis.csv"), sep='\t')
    em_result = pd.read_csv(os.path.join(em_dir, "filtered_splice_pair_analysis.csv"), sep='\t')

  return default_result, em_result

# select donor-acceptor pair that are found in MANE annotation
def select_mane_type(default_dir, em_dir, default_result, em_result):
  # read donor-acceptor pairs from MANE
  mane_junctions = pd.read_csv("data/gencode_v37/splice_pair_analysis.csv", sep='\t')

  # select donor-acceptor pairs that are present in the MANE junctions, and sort by count
  default_selected = default_result[default_result["donor-acceptor"].isin(mane_junctions["donor-acceptor"])]
  default_selected = default_selected.sort_values(by="count", ascending=False)
  default_selected.to_csv(os.path.join(default_dir, "filtered_splice_pair_selected.csv"), sep='\t', index=False) # save data
  
  em_selected = em_result[em_result["donor-acceptor"].isin(mane_junctions["donor-acceptor"])]
  em_selected = em_selected.sort_values(by="count", ascending=False)
  em_selected.to_csv(os.path.join(em_dir, "filtered_splice_pair_selected.csv"), sep='\t', index=False) # save data

  return default_selected, em_selected

if __name__ == "__main__":
  default_dir = "data/default"
  em_dir = "data/edge_matching"
  default_no_ref_dir = "data/no_ref/default"
  em_no_ref_dir = "data/no_ref/edge_matching"
  default_result, em_result = read_analysis_result(default_dir, em_dir)
  default_no_ref_result, em_no_ref_result = read_analysis_result(default_no_ref_dir, em_no_ref_dir)
  
  # generate a heat map of donor-acceptor frequency
  default_result[["donor", "acceptor"]] = default_result['donor-acceptor'].str.split('-', expand=True)
  em_result[["donor", "acceptor"]] = em_result['donor-acceptor'].str.split('-', expand=True)
  default_no_ref_result[["donor", "acceptor"]] = default_no_ref_result['donor-acceptor'].str.split('-', expand=True)
  em_no_ref_result[["donor", "acceptor"]] = em_no_ref_result['donor-acceptor'].str.split('-', expand=True)

  fig = heatmap(default_result, "Default mode, with reference")
  fig.savefig('figures/filtered_sample_heatmap_default.png', dpi=300)
  fig = heatmap(em_result, "Edge-matching mode, with reference")
  fig.savefig('figures/filtered_sample_heatmap_em.png', dpi=300)

  fig = heatmap(default_no_ref_result, "Default mode, no reference")
  fig.savefig('figures/filtered_sample_heatmap_default_no_ref.png', dpi=300)
  fig = heatmap(em_no_ref_result, "Default mode, no reference")
  fig.savefig('figures/filtered_sample_heatmap_em_no_ref.png', dpi=300)

  # select donor-acceptor pair sequences that are found in MANE annotation, and sort by count
  default_selected, em_selected = select_mane_type(default_dir, em_dir, default_result, em_result)
  default_no_ref_selected, em_no_ref_selected = select_mane_type(default_no_ref_dir, em_no_ref_dir, default_no_ref_result, em_no_ref_result)
  
  # plot the results
  fig, ax = plt.subplots()
  ax = plot(default_selected, ax, "Default mode, with reference")
  fig.tight_layout()
  fig.savefig('figures/filtered_sample_analysis_default.png', dpi=300)

  fig,ax = plt.subplots()
  ax = plot(em_selected, ax, "Edge-matching mode, with reference")
  fig.tight_layout()
  fig.savefig('figures/filtered_sample_analysis_em.png', dpi=300)

  fig, ax = plt.subplots()
  ax = plot(default_selected, ax, "Default mode, no reference")
  fig.tight_layout()
  fig.savefig('figures/filtered_sample_analysis_default_no_ref.png', dpi=300)

  fig,ax = plt.subplots()
  ax = plot(em_selected, ax, "Edge-matching mode, no reference")
  fig.tight_layout()
  fig.savefig('figures/filtered_sample_analysis_em_no_ref.png', dpi=300)
  
  plt.show()