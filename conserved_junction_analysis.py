import csv
import os

## This script generates a 100 bp flanking region around donor and acceptor site 
## for each validated junction.

# Generate the coordinates for flanking regions around donor and acceptor site 
# for each validated junction.
# Output: BED format of the 100 bp flanking region.
# Label: arbitrary junction number
def flank(input_dir):
  input_file = os.path.join(input_dir, "conserved_non_canonical.csv")
  output_bed = os.path.join(input_dir, "conserved_jucntions.bed")
  flank = 50

  with open(input_file) as infile, open(output_bed, "w") as outfile:
    reader = csv.DictReader(infile, delimiter="\t")
    for i, row in enumerate(reader, 1):
      chrom = row["chrom"]
      start = int(row["start"])
      end = int(row["end"])

      # donor site (start) BED region: [start - 50, start + 50)
      start_bed_start = max(start - flank, 0)
      start_bed_end = start + flank
      outfile.write(f"{chrom}\t{start_bed_start}\t{start_bed_end}\tjunction{i}_start\n")

      # acceptor site (end) BED region: [end - 50, end + 50)
      end_bed_start = max(end - flank, 0)
      end_bed_end = end + flank
      outfile.write(f"{chrom}\t{end_bed_start}\t{end_bed_end}\tjunction{i}_end\n")

if __name__ == "__main__":
  em_dir = "data/edge_matching"
  em_dir_no_ref = "data/no_ref/edge_matching"

  flank(em_dir)
  flank(em_dir_no_ref)