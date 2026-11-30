"""Shared tiny fixtures for unit tests (stdlib only)."""
import os
import random
import sys
import tempfile

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(REPO, "scripts"))
os.environ.setdefault("MPLBACKEND", "Agg")

COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


def tmpdir():
    return tempfile.mkdtemp(prefix="ncsplice_test_")


def strand_fixture(d):
    """chrT with one + strand and one - strand two-exon MANE transcript, both with
    sense motif GG-AG (non-canonical). Returns dict of ground-truth introns
    (0-based half-open genomic coordinates, i.e. TieCov/BED convention)."""
    rng = random.Random(1)
    g = [rng.choice("ACGT") for _ in range(400)]
    # + transcript TP: exons 11-30, 61-80 (1-based) -> intron [30, 60)
    g[30:32] = list("GG"); g[58:60] = list("AG")
    # - transcript TM: exons 201-220, 251-270 -> intron [220, 250);
    # sense motif GG-AG => genomic forward: rc(AG)=CT at start, rc(GG)=CC at end
    g[220:222] = list("CT"); g[248:250] = list("CC")
    with open(os.path.join(d, "genome.fa"), "w") as fh:
        fh.write(">chrT\n" + "".join(g) + "\n")
    rows = [("TP", "+", 11, 30), ("TP", "+", 61, 80), ("TM", "-", 251, 270), ("TM", "-", 201, 220)]
    with open(os.path.join(d, "mane.gtf"), "w") as fh:
        for t, st, s, e in rows:
            fh.write(f'chrT\tT\texon\t{s}\t{e}\t.\t{st}\t.\tgene_id "G{t}"; '
                     f'transcript_id "{t}"; tag "MANE_Select";\n')
    return {"plus": ("chrT", 30, 60, "+"), "minus": ("chrT", 220, 250, "-")}


def write_junction_bed(path, rows):
    """rows: (chrom, start, end, count, strand) in TieCov format (header line first)."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write("track name=junctions\n")
        for i, (c, s, e, n, st) in enumerate(rows, 1):
            fh.write(f"{c}\t{s}\t{e}\tJUNC{i:08d}\t{n}\t{st}\n")


def mane_sites(d):
    """Write d/sites.csv (splice_sites.mane.csv format) from strand_fixture's mane.gtf."""
    import helpers
    coords = helpers.extract_pair_coordinates(os.path.join(d, "mane.gtf"))
    coords.to_csv(os.path.join(d, "coords.bed"), sep="\t", index=False)
    helpers.extract_pair_seqs([os.path.join(d, "coords.bed"), os.path.join(d, "genome.fa"),
                               os.path.join(d, "sites.csv")])
    return os.path.join(d, "sites.csv")
