import pandas as pd
import numpy as np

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
  df["donor_end"] = np.where(df["donor_start"].isna(), np.nan, df["donor_start"] + 2)
  df["acceptor_end"] = np.where(df["acceptor_start"].isna(), np.nan, df["acceptor_start"] + 2)

  # extract splice pairs
  splice_pairs = df[["seqname", "strand", "donor_start", "donor_end", "acceptor_start", "acceptor_end", "transcript_id"]]
  splice_pairs = splice_pairs.dropna(subset=["donor_start", "acceptor_start", "donor_end", "acceptor_end"])
  splice_pairs[["donor_start", "donor_end", "acceptor_start", "acceptor_end"]] = splice_pairs[["donor_start", "donor_end", "acceptor_start", "acceptor_end"]].astype("int") # convert coordinates to int
  splice_pairs.sort_values(by=["seqname", "donor_start", "acceptor_start"], inplace=True) # sort splice pairs

  return splice_pairs

if __name__ == "__main__":
  # GTF annotation file paths for MANE exons
  gencode_v42_annotations = "data/gencode_v42/mane.v42.gtf"
  gencode_v47_annotations = "data/gencode_v47/mane.v47.gtf"

  # extract donor-acceptor coordinates
  v42_intron_coords = extract_pair_coordinates(gencode_v42_annotations)
  v47_intron_coords = extract_pair_coordinates(gencode_v47_annotations)

  # write donor-acceptor coordiantes
  v42_intron_coords.to_csv("data/gencode_v42/splice_coords.mane.v42.bed", sep='\t', index=False)
  v47_intron_coords.to_csv("data/gencode_v47/splice_coords.mane.v47.bed", sep='\t', index=False)