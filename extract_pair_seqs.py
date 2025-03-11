from Bio import SeqIO
from Bio.Seq import Seq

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

if __name__ == "__main__":
    # input file paths formmatting as [splice_coords.bed, ref.fa, output.csv]
    genecode_v42 = ["data/gencode_v42/splice_coords.mane.v42.bed", "data/gencode_v42/GRCh38.p13.genome.fa", "data/gencode_v42/splice_sites.mane.v42.csv"]
    genecode_v47 = ["data/gencode_v47/splice_coords.mane.v47.bed", "data/gencode_v47/GRCh38.p14.genome.fa", "data/gencode_v47/splice_sites.mane.v47.csv"]

    extract_pair_seqs(genecode_v42)
    extract_pair_seqs(genecode_v47)