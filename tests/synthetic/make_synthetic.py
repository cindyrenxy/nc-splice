"""Generate the deterministic synthetic integration dataset for nc-splice.

Writes (under --outdir, default tests/synthetic/data):
    genome.fa            two artificial chromosomes (chrS1, chrS2)
    annotation.gtf       GENCODE-style gene/transcript/exon records; MANE_Select tags
    chimp.fa, mouse.fa   "other species" genomes for BLAST (1% / 25% substitutions)
    fastq/SYN0{1,2}_{1,2}.fastq.gz   perfect paired-end 75 bp reads
    expected.json        ground truth for tests/synthetic/check_outputs.py

Read design: every fragment is generated for exactly one junction. Read 1 crosses
that junction (anchors >= 20 bp each side); read 2 lies entirely inside the
downstream exon. Each fragment therefore contributes exactly one junction-spanning
read, so the expected junction read count is the number of fragments.

Usage: python tests/synthetic/make_synthetic.py [--outdir DIR] [--seed N]
"""
import argparse
import gzip
import json
import logging
import os
import random

logging.basicConfig(level=logging.INFO, format="%(asctime)s [make_synthetic] %(message)s")
log = logging.getLogger(__name__)

READ_LEN = 75
MIN_ANCHOR = 20
CANONICAL = {"GT-AG", "GC-AG", "AT-AC"}   # same definition as the pipeline
HIGH = [70, 70]   # fragments per sample -> 140 total: passes 100 only after merging
LOW = [30, 30]    # 60 total: below the 100-read threshold
SAMPLES = ["SYN01", "SYN02"]
COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


# Gene designs. Exons/introns are listed in TRANSCRIPT order; motifs are in
# transcript (sense) orientation: donor = first 2 intron bases, acceptor = last 2.
# 'support' = fragments per sample spanning that intron.
GENES = [
    dict(gene="GSYN0001.1", tx="TSYN0001.1", chrom="chrS1", strand="+", start=1001, mane=True,
         exons=[400, 400, 400, 400],
         introns=[dict(len=350, motif="GT-AG", support=HIGH, label="J1_plus_GT-AG"),
                  dict(len=420, motif="GC-AG", support=HIGH, label="J2_plus_GC-AG"),
                  dict(len=380, motif="AT-AC", support=HIGH, label="J3_plus_AT-AC")]),
    dict(gene="GSYN0002.1", tx="TSYN0002.1", chrom="chrS1", strand="-", start=5001, mane=True,
         exons=[400, 400, 400],
         introns=[dict(len=400, motif="GT-AG", support=HIGH, label="J4_minus_GT-AG"),
                  dict(len=450, motif="GT-TG", support=HIGH, label="J5_minus_NC_high")]),
    dict(gene="GSYN0006.1", tx="TSYN0006.1", chrom="chrS1", strand="-", start=8001, mane=True,
         exons=[400, 400, 400],
         introns=[dict(len=380, motif="AG-GG", support=LOW, label="J6_minus_NC_low"),
                  dict(len=360, motif="GT-AG", support=HIGH, label="J7_minus_GT-AG")]),
    dict(gene="GSYN0003.1", tx="TSYN0003.1", chrom="chrS2", strand="+", start=1001, mane=True,
         exons=[400, 600, 400],
         introns=[dict(len=400, motif="GA-AG", support=HIGH, label="J8_plus_NC_high"),
                  dict(len=420, motif="GT-AG", support=HIGH, label="J10_plus_GT-AG")],
         # Unannotated isoform splicing out exon2[150:450] with a non-canonical motif.
         novel=dict(exon_index=1, cut_start=150, cut_end=450, motif="TA-GA",
                    support=HIGH, label="J9_plus_NC_novel")),
    dict(gene="GSYN0005.1", tx="TSYN0005.1", chrom="chrS2", strand="+", start=5001, mane=False,
         exons=[400, 400],
         introns=[dict(len=380, motif="GT-AG", support=HIGH, label="J11_plus_nonMANE_gene")]),
    dict(gene="GSYN0007.1", tx="TSYN0007.1", chrom="chrS2", strand="+", start=8001, mane=True,
         exons=[400, 400, 400],
         introns=[dict(len=390, motif="AA-AG", support=LOW, label="J12_plus_NC_low"),
                  dict(len=370, motif="GT-AG", support=HIGH, label="J13_plus_GT-AG")]),
]
CHROM_LEN = {"chrS1": 12000, "chrS2": 12000}


def other_base(rng, avoid):
    return rng.choice([b for b in "ACGT" if b not in avoid])


def genomic_layout(g):
    """Return genomic-order exon intervals [(s1,e1) 1-based incl.] and intron list
    with genomic 0-based half-open [start0, end) plus transcript-order index."""
    ex_t, in_t = g["exons"], g["introns"]
    if g["strand"] == "+":
        ex_g, in_g = ex_t, list(range(len(in_t)))
    else:
        ex_g, in_g = ex_t[::-1], list(range(len(in_t)))[::-1]
    pos = g["start"]
    exons, introns = [], []
    for k, elen in enumerate(ex_g):
        exons.append((pos, pos + elen - 1))
        pos += elen
        if k < len(in_g):
            ti = in_g[k]
            ilen = in_t[ti]["len"]
            introns.append(dict(tindex=ti, start0=pos - 1, end=pos - 1 + ilen))
            pos += ilen
    return exons, introns


def build(outdir, seed):
    rng = random.Random(seed)
    genome = {c: [rng.choice("ACGT") for _ in range(n)] for c, n in CHROM_LEN.items()}
    junctions = []

    def set_intron(chrom, start0, end, motif_sense, strand):
        """Write motif bases at the intron ends (genomic forward strand) and make the
        flanking exon bases differ so the junction cannot slide by one base."""
        d, a = motif_sense.split("-")
        if strand == "+":
            left, right = d, a            # genomic 5' end, 3' end
        else:
            left, right = rc(a), rc(d)
        seq = genome[chrom]
        seq[start0:start0 + 2] = list(left)
        seq[end - 2:end] = list(right)
        # exon base before intron must differ from last intron base; exon base after
        # intron must differ from first intron base (prevents shift-equivalence).
        seq[start0 - 1] = other_base(rng, {seq[end - 1]})
        seq[end] = other_base(rng, {seq[start0]})

    designs = []
    for g in GENES:
        exons, introns = genomic_layout(g)
        for itv in introns:
            spec = g["introns"][itv["tindex"]]
            set_intron(g["chrom"], itv["start0"], itv["end"], spec["motif"], g["strand"])
            junctions.append(dict(
                label=spec["label"], gene=g["gene"], chrom=g["chrom"], strand=g["strand"],
                start0=itv["start0"], end=itv["end"], motif=spec["motif"],
                support=spec["support"], annotated=True, mane_transcript=g["mane"],
                in_mane_gene_region=g["mane"]))
        designs.append((g, exons, introns))

    # Novel (unannotated) junction inside an exon of a MANE gene (+ strand only here)
    for g, exons, _ in designs:
        nv = g.get("novel")
        if not nv:
            continue
        assert g["strand"] == "+"
        es, _ = exons[nv["exon_index"]]
        start0 = es - 1 + nv["cut_start"]
        end = es - 1 + nv["cut_end"]
        set_intron(g["chrom"], start0, end, nv["motif"], "+")
        junctions.append(dict(
            label=nv["label"], gene=g["gene"], chrom=g["chrom"], strand="+",
            start0=start0, end=end, motif=nv["motif"], support=nv["support"],
            annotated=False, mane_transcript=False, in_mane_gene_region=True))

    gstr = {c: "".join(s) for c, s in genome.items()}

    # Verify motifs as written (guards against overlapping edits)
    for j in junctions:
        s = gstr[j["chrom"]]
        intr = s[j["start0"]:j["end"]]
        sense = intr if j["strand"] == "+" else rc(intr)
        got = f"{sense[:2]}-{sense[-2:]}"
        assert got == j["motif"], (j["label"], got)

    # ---------------- reads ----------------
    def mrna_segments(g, exons, extra_cut=None):
        """Genomic exon pieces (0-based half-open) in genomic order, optional cut."""
        segs = [(s - 1, e) for s, e in exons]
        if extra_cut:
            k, cs, ce = extra_cut
            s0, e0 = segs[k]
            segs = segs[:k] + [(s0, s0 + cs), (s0 + ce, e0)] + segs[k + 1:]
        return segs

    reads = {s: [] for s in SAMPLES}

    def make_fragments(chrom, strand, segs, jgen, support, label):
        """segs: genomic-order segments; jgen: index i such that the junction lies
        between segs[i] and segs[i+1]. Build fragments in transcript orientation."""
        s = gstr[chrom]
        pieces = [s[a:b] for a, b in segs]
        if strand == "+":
            mrna = "".join(pieces)
            jpos = sum(len(p) for p in pieces[:jgen + 1])
            la, lb = len(pieces[jgen]), len(pieces[jgen + 1])
        else:
            mrna = rc("".join(pieces))
            # in transcript orientation the junction is after the reversed pieces
            rev = pieces[::-1]
            jt = len(pieces) - 2 - jgen
            jpos = sum(len(p) for p in rev[:jt + 1])
            la, lb = len(rev[jt]), len(rev[jt + 1])
        assert lb >= READ_LEN + 10 and la >= MIN_ANCHOR
        for si, sample in enumerate(SAMPLES):
            for n in range(support[si]):
                a = rng.randint(MIN_ANCHOR, READ_LEN - MIN_ANCHOR)
                lo, hi = max(READ_LEN + a, 150), min(lb + a, 300)
                L = rng.randint(lo, hi)
                fs = jpos - a
                frag = mrna[fs:fs + L]
                ra, rb = frag[:READ_LEN], rc(frag[-READ_LEN:])
                if rng.random() < 0.5:
                    ra, rb = rb, ra
                reads[sample].append((f"{label}.{n}", ra, rb))

    for g, exons, introns in designs:
        segs = mrna_segments(g, exons)
        for gi, itv in enumerate(introns):
            spec = g["introns"][itv["tindex"]]
            make_fragments(g["chrom"], g["strand"], segs, gi, spec["support"], spec["label"])
        nv = g.get("novel")
        if nv:
            k = nv["exon_index"]
            nsegs = mrna_segments(g, exons, (k, nv["cut_start"], nv["cut_end"]))
            make_fragments(g["chrom"], "+", nsegs, k, nv["support"], nv["label"])

    # ---------------- write files ----------------
    os.makedirs(os.path.join(outdir, "fastq"), exist_ok=True)
    with open(os.path.join(outdir, "genome.fa"), "w") as fh:
        for c, s in gstr.items():
            fh.write(f">{c}\n")
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")

    def mutate(rate, prefix, r):
        out = {}
        for c, s in gstr.items():
            out[f"{prefix}_{c}"] = "".join(
                other_base(r, {b}) if r.random() < rate else b for b in s)
        return out

    for name, rate, sseed in [("chimp", 0.01, seed + 1), ("mouse", 0.25, seed + 2)]:
        sp = mutate(rate, name, random.Random(sseed))
        with open(os.path.join(outdir, f"{name}.fa"), "w") as fh:
            for c, s in sp.items():
                fh.write(f">{c}\n")
                for i in range(0, len(s), 60):
                    fh.write(s[i:i + 60] + "\n")

    with open(os.path.join(outdir, "annotation.gtf"), "w") as fh:
        fh.write("##description: nc-splice synthetic annotation (GENCODE-style)\n")
        for g, exons, _ in designs:
            tag = ' tag "MANE_Select";' if g["mane"] else ""
            gs, ge = exons[0][0], exons[-1][1]
            ga = f'gene_id "{g["gene"]}"; gene_type "protein_coding"; gene_name "{g["gene"][:8]}";'
            ta = f'{ga} transcript_id "{g["tx"]}"; transcript_type "protein_coding";'
            fh.write(f'{g["chrom"]}\tSYNTH\tgene\t{gs}\t{ge}\t.\t{g["strand"]}\t.\t{ga}\n')
            fh.write(f'{g["chrom"]}\tSYNTH\ttranscript\t{gs}\t{ge}\t.\t{g["strand"]}\t.\t{ta}{tag}\n')
            order = exons if g["strand"] == "+" else exons[::-1]
            for n, (s, e) in enumerate(order, 1):
                fh.write(f'{g["chrom"]}\tSYNTH\texon\t{s}\t{e}\t.\t{g["strand"]}\t.\t'
                         f'{ta} exon_number {n};{tag}\n')

    for sample, recs in reads.items():
        order = list(range(len(recs)))
        random.Random(seed + 10).shuffle(order)
        for mate in (1, 2):
            path = os.path.join(outdir, "fastq", f"{sample}_{mate}.fastq.gz")
            with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as gz:
                for i in order:
                    name, r1, r2 = recs[i]
                    seq = r1 if mate == 1 else r2
                    gz.write(f"@{sample}.{name}/{mate}\n{seq}\n+\n{'I' * len(seq)}\n".encode())

    # ---------------- expected outcomes ----------------
    for j in junctions:
        total = sum(j["support"])
        nc = j["motif"] not in CANONICAL
        passes = total >= 100
        j.update(
            total_support=total,
            non_canonical=nc,
            passes_threshold=passes,
            # survives samtools view -L mane.genes.bed (reads overlap a MANE gene)
            expected_in_filtered_junctions=j["in_mane_gene_region"],
            expected_in_seqs=j["in_mane_gene_region"] and passes,
            # MANE-validated non-canonical set, biologically correct definition
            expected_conserved_correct=(j["annotated"] and j["mane_transcript"] and nc and passes),
        )
        # Current (historical) code: minus-strand MANE coordinates are offset by 2 bp
        # (see tests/unit/test_strand_coordinates.py), so only + strand can match.
        j["expected_conserved_current_code"] = j["expected_conserved_correct"] and j["strand"] == "+"

    mane_introns = [dict(label=j["label"], chrom=j["chrom"], strand=j["strand"],
                         start0=j["start0"], end=j["end"], motif=j["motif"])
                    for j in junctions if j["annotated"] and j["mane_transcript"]]
    expected = dict(
        seed=seed, samples=SAMPLES, read_len=READ_LEN, min_junction_reads=100,
        canonical=sorted(CANONICAL),
        mane_genes=sorted(g["gene"] for g in GENES if g["mane"]),
        mane_transcripts=sorted(g["tx"] for g in GENES if g["mane"]),
        mane_exon_count=sum(len(g["exons"]) for g in GENES if g["mane"]),
        mane_introns=mane_introns,
        junctions=junctions,
        reads_per_sample={s: len(r) for s, r in reads.items()},
    )
    with open(os.path.join(outdir, "expected.json"), "w") as fh:
        json.dump(expected, fh, indent=1)
    log.info("Wrote synthetic dataset to %s (%d junctions, %s read pairs/sample)",
             outdir, len(junctions), expected["reads_per_sample"])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--outdir", default="tests/synthetic/data")
    ap.add_argument("--seed", type=int, default=20261103)
    args = ap.parse_args()
    build(args.outdir, args.seed)


if __name__ == "__main__":
    main()
