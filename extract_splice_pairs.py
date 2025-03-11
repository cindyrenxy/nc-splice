from Bio import SeqIO
from Bio.Seq import Seq

# load reference genome into a dictionary
ref_genome = SeqIO.to_dict(SeqIO.parse("data/gencode_v42/GRCh38.p13.genome.fa", "fasta"))

# read donor-acceptor coordinates and extract sequences
with open("splice_coords.mane.v42.bed") as f, open("splice_sites.mane.v42.csv", "w") as out_f:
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



