"""Check synthetic-run outputs against the ground truth in expected.json.

Two kinds of checks:
  [truth]  output must equal what the design dictates (pipeline correctness)
  [char]   characterisation of current tool/code behaviour that is scientifically
           relevant (documented findings; a change here must be reviewed, not ignored)

Usage: python tests/synthetic/check_outputs.py [--modes ref,no_ref] [--expected ...] [--results ...] [--figures ...]
  --modes: the alignment_modes of the run; outputs of other modes must not exist.
Exit status 0 only if every check passes.
"""
import argparse
import csv
import json
import os
import re
import sys

COMP = str.maketrans("ACGT", "TGCA")
ALL_MODES = ["ref", "no_ref"]
MODES = ALL_MODES   # set from --modes
STYLES = ["default", "edge_matching"]
SUFFIX = {"ref": "", "no_ref": "_no_ref"}
CONS_DIR = {"ref": "em", "no_ref": "em_no_ref"}


def mode_figures(mode):
    s = SUFFIX[mode]
    return ([f"filtered_sample_heatmap_{t}{s}.png" for t in ("default", "em")]
            + [f"filtered_sample_analysis_{t}{s}.png" for t in ("default", "em")]
            + [f"non_canonical_distribution{s}.png", f"conserved_non_canonical_distribution{s}.png",
               f"chimp_eval{s}.png", f"mouse_eval{s}.png"])


def mode_paths(mode, R, figures):
    """Every path owned by one alignment mode (used to check deselected modes wrote nothing)."""
    return ([os.path.join(R, "alignment", d) for d in (mode, f"{mode}_sorted")]
            + [os.path.join(R, "junctions", mode), os.path.join(R, "conservation", CONS_DIR[mode])]
            + ([os.path.join(R, "alignment", "hisat2_index_ref")] if mode == "ref" else [])
            + [os.path.join(figures, f) for f in mode_figures(mode)])


def rc(s):
    return s.translate(COMP)[::-1]


class Checker:
    def __init__(self):
        self.n_pass = 0
        self.failures = []

    def check(self, kind, name, ok, detail=""):
        status = "PASS" if ok else "FAIL"
        print(f"  {status}  [{kind}] {name}" + (f"  -- {detail}" if detail and not ok else ""))
        if ok:
            self.n_pass += 1
        else:
            self.failures.append(f"[{kind}] {name}: {detail}")


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_junction_bed(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("track"):
                continue
            c, s, e, _id, n, strand = line.rstrip("\n").split("\t")
            out[(c, int(s), int(e))] = (int(n), strand)
    return out


def model_tiecov_strand(j, mode):
    """Observed HISAT2 2.2.1 behaviour: XS (strand) is set for canonical motifs, and
    for annotated splice sites when the index was built with --ss; otherwise absent,
    and TieCov writes '.'."""
    if j["motif"] in CANONICAL or (mode == "ref" and j["annotated"]):
        return j["strand"]
    return "."


def orientation_candidates(j):
    """(motif_if_plus, motif_if_minus) for a designed junction."""
    d, a = j["motif"].split("-")
    other = f"{rc(a)}-{rc(d)}"
    return (j["motif"], other) if j["strand"] == "+" else (other, j["motif"])


def expected_orientation(j, mode):
    """(orientation, reported motif, xs_strand) sample_analysis.py must write."""
    xs = model_tiecov_strand(j, mode)
    if j["annotated"] and j["mane_transcript"]:
        return "mane", j["motif"], xs
    if xs != ".":
        return "xs", j["motif"], xs
    return "unknown", ".-.", xs


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--expected", default="tests/synthetic/data/expected.json")
    ap.add_argument("--results", default="results/synthetic")
    ap.add_argument("--figures", default="figures/synthetic")
    ap.add_argument("--logs", default="logs/synthetic")
    ap.add_argument("--modes", default=",".join(ALL_MODES),
                    help="comma-separated alignment_modes of the run (default: ref,no_ref)")
    args = ap.parse_args()
    global MODES
    MODES = args.modes.split(",")
    assert MODES and set(MODES) <= set(ALL_MODES), MODES

    exp = json.load(open(args.expected))
    global CANONICAL
    CANONICAL = set(exp["canonical"])
    J = exp["junctions"]
    R = args.results
    ck = Checker()

    print("== MANE extraction (prepare_mane, mane_analysis)")
    gene_ids = open(os.path.join(R, "mane/mane.gene_ids.txt")).read().split()
    ck.check("truth", "mane.gene_ids.txt == MANE genes", sorted(gene_ids) == exp["mane_genes"],
             f"{gene_ids}")
    bed_genes = [l.split("\t")[4].strip() for l in open(os.path.join(R, "mane/mane.genes.bed"))]
    ck.check("truth", "mane.genes.bed excludes non-MANE gene", sorted(bed_genes) == exp["mane_genes"],
             f"{bed_genes}")
    n_exons = sum(1 for _ in open(os.path.join(R, "mane/mane.gtf")))
    ck.check("truth", "mane.gtf exon count", n_exons == exp["mane_exon_count"],
             f"{n_exons} != {exp['mane_exon_count']}")
    sites = read_tsv(os.path.join(R, "mane/splice_sites.mane.csv"))
    got = set()
    for r in sites:
        a = dict(re.findall(r'(\w+) "([^"]+)"', r["attribute"]))
        if r["strand"] == "+":
            s, e = int(a["donor_start"]), int(a["acceptor_end"])
        else:
            s, e = int(a["acceptor_start"]), int(a["donor_end"])
        got.add((r["chrom"], r["strand"], s, e, f'{r["donor"]}-{r["acceptor"]}'))
    want = {(m["chrom"], m["strand"], m["start0"], m["end"], m["motif"]) for m in exp["mane_introns"]}
    ck.check("truth", "MANE introns: coordinates + strand-aware dinucleotides", got == want,
             f"missing {want - got}, extra {got - want}")

    print("== Alignment (build_index_*, align)")
    for mode in MODES:
        for i in range(1, len(exp["samples"]) + 1):
            log = open(os.path.join(args.logs, f"align_{mode}_{i}.log")).read()
            rate = float(re.search(r"([\d.]+)% overall alignment rate", log).group(1))
            ck.check("truth", f"{mode} sample {i} overall alignment rate >= 99%", rate >= 99.0, f"{rate}%")

    print("== Junction extraction (sort_bam, tiebrush, MANE region filter, tiecov)")
    for mode in MODES:
        for style in STYLES:
            bed = read_junction_bed(os.path.join(R, f"junctions/{mode}/{style}/filtered.out.junctions.bed"))
            want = {(j["chrom"], j["start0"], j["end"]): j for j in J if j["expected_in_filtered_junctions"]}
            ck.check("truth", f"{mode}/{style}: junction set == junctions in MANE gene regions",
                     set(bed) == set(want), f"missing {set(want) - set(bed)}, extra {set(bed) - set(want)}")
            bad = {k: (bed[k][0], want[k]["total_support"]) for k in want if k in bed
                   and bed[k][0] != want[k]["total_support"]}
            ck.check("truth", f"{mode}/{style}: read counts == designed support (summed over samples)",
                     not bad, f"{bad}")
            bad = {want[k]["label"]: (bed[k][1], model_tiecov_strand(want[k], mode)) for k in want
                   if k in bed and bed[k][1] != model_tiecov_strand(want[k], mode)}
            ck.check("char", f"{mode}/{style}: strand '.' exactly for unstranded non-canonical junctions",
                     not bad, f"{bad}")

    print("== Junction classification (sample_analysis: threshold + dinucleotides)")
    for mode in MODES:
        for style in STYLES:
            seqs = read_tsv(os.path.join(R, f"junctions/{mode}/{style}/filtered_splice_pair_seqs.txt"))
            got, cand, orient, xs = {}, {}, {}, {}
            for r in seqs:
                a = dict(re.findall(r'(\w+) "([^"]+)"', r["attribute"]))
                k = (r["chrom"], int(a["junction_start"]), int(a["junction_end"]))
                got[k] = (f'{r["donor"]}-{r["acceptor"]}', int(r["count"]))
                cand[k] = (r["motif_if_plus"], r["motif_if_minus"])
                orient[k], xs[k] = r["orientation"], r["xs_strand"]
            want = {(j["chrom"], j["start0"], j["end"]): j for j in J if j["expected_in_seqs"]}
            ck.check("truth", f"{mode}/{style}: only junctions with >= 100 reads kept",
                     set(got) == set(want), f"missing {set(want) - set(got)}, extra {set(got) - set(want)}")
            bad = {want[k]["label"]: got[k][1] for k in want if k in got
                   and got[k][1] != want[k]["total_support"]}
            ck.check("truth", f"{mode}/{style}: one row per structural junction, summed support",
                     not bad and len(seqs) == len(got), f"{bad}")
            bad = {want[k]["label"]: (orient[k], got[k][0], xs[k]) for k in want if k in got
                   and (orient[k], got[k][0], xs[k]) != expected_orientation(want[k], mode)}
            ck.check("truth", f"{mode}/{style}: MANE junctions oriented by MANE strand, others by XS "
                     f"or 'unknown' (no motif)", not bad, f"{bad}")
            bad = {want[k]["label"]: cand[k] for k in want if k in cand
                   and cand[k] != orientation_candidates(want[k])}
            ck.check("truth", f"{mode}/{style}: both orientation motif candidates correct", not bad, f"{bad}")

    print("== Motif frequencies (sample_analysis: filtered_splice_pair_analysis.csv)")
    for mode in MODES:
        for style in STYLES:
            rows = read_tsv(os.path.join(R, f"junctions/{mode}/{style}/filtered_splice_pair_analysis.csv"))
            got = {r["donor-acceptor"]: int(float(r["count"])) for r in rows}
            want = {}
            for j in J:
                o, motif, _ = expected_orientation(j, mode)
                if j["expected_in_seqs"] and o != "unknown":
                    want[motif] = want.get(motif, 0) + j["total_support"]
            ck.check("truth", f"{mode}/{style}: read-weighted motif counts == design "
                     f"(each oriented junction once; unknown orientation excluded)", got == want,
                     f"got {got}, expected {want}")

    print("== MANE validation (mane_validated_junction: structural match on chrom/start/end)")
    for mode in MODES:
        rows = read_tsv(os.path.join(R, f"junctions/{mode}/edge_matching/conserved_non_canonical.csv"))
        got = {(r["chrom"], int(r["start"]), int(r["end"])): r for r in rows}
        want = {(j["chrom"], j["start0"], j["end"]): j for j in J if j["expected_conserved_correct"]}
        ck.check("truth", f"{mode}/em: MANE-matched non-canonical set == biological expectation",
                 set(got) == set(want), f"got {sorted(got)}, expected {sorted(want)}")
        exp_agree = {k: model_tiecov_strand(j, mode) == j["strand"] for k, j in want.items()}
        bad = {want[k]["label"]: (got[k]["xs_agrees_with_mane"], exp_agree[k]) for k in want if k in got
               and (got[k]["xs_agrees_with_mane"] == "True") != exp_agree[k]}
        ck.check("truth", f"{mode}/em: xs_agrees_with_mane reported (QC only, not required)",
                 not bad, f"{bad}")
        bad = {want[k]["label"]: (got[k]["donor-acceptor"], got[k]["strand"], got[k]["count"])
               for k in want if k in got
               and (got[k]["donor-acceptor"], got[k]["strand"], int(got[k]["count"]))
               != (want[k]["motif"], want[k]["strand"], want[k]["total_support"])}
        ck.check("truth", f"{mode}/em: annotated motif, MANE strand and read count reported", not bad, f"{bad}")
        print(f"        note: {mode}/em (label, xs_strand, xs_agrees_with_mane): "
              f"{sorted((want[k]['label'], got[k]['xs_strand'], got[k]['xs_agrees_with_mane']) for k in want if k in got)}")

    print("== Strand audit (strand_audit: unknown strand, match types, before/after)")
    for mode in MODES:
        rows = read_tsv(os.path.join(R, f"junctions/{mode}/strand_audit.tsv"))
        audit = {(r["mode"], r["level"], r["subset"], r["metric"]): r for r in rows}
        ck.check("truth", f"{mode}: strand audit has only this mode's rows",
                 {r["mode"] for r in rows} == {f"{mode}_default", f"{mode}_em"}, f"{ {r['mode'] for r in rows} }")
        for style, tag in [("default", "default"), ("edge_matching", "em")]:
            name = f"{mode}_{tag}"
            seqs = [j for j in J if j["expected_in_seqs"]]
            unk = [j for j in seqs if model_tiecov_strand(j, mode) == "."]
            nc = [j for j in J if j["expected_conserved_correct"]]
            legacy_nc = [j for j in nc if j["strand"] == "+" and model_tiecov_strand(j, mode) == "+"]
            n_nc_mane = sum(m["motif"] not in CANONICAL for m in exp["mane_introns"])
            n_unknown = sum(expected_orientation(j, mode)[0] == "unknown" for j in seqs)
            want = {
                ("analysis_set", "all", "junctions_motif_orientation_unknown"): (n_unknown, len(seqs)),
                ("analysis_set", "all", "junctions_without_xs_consensus"): (len(unk), len(seqs)),
                ("analysis_set", "all", "read_support_without_xs_consensus"):
                    (sum(j["total_support"] for j in unk), sum(j["total_support"] for j in seqs)),
                ("analysis_set", "non_canonical_mane", "coordinate_matches"): (len(nc), n_nc_mane),
                ("analysis_set", "non_canonical_mane", "coordinate_matches_xs_agrees_with_mane"):
                    (sum(model_tiecov_strand(j, mode) == j["strand"] for j in nc), len(nc)),
                ("analysis_set", "non_canonical_mane", "coordinate_matches_minus_strand_mane"):
                    (sum(j["strand"] == "-" for j in nc), len(nc)),
                ("analysis_set", "non_canonical_mane", "legacy_coordinate_matches"):
                    (len(legacy_nc), n_nc_mane),
                ("analysis_set", "non_canonical_mane", "legacy_matches_retained_after_fix"):
                    (len(legacy_nc), len(legacy_nc)),
            }
            bad = {}
            for (level, subset, metric), (num, den) in want.items():
                r = audit.get((name, level, subset, metric))
                g = None if r is None else (int(r["numerator"]), int(r["denominator"] or 0))
                if g != (num, den):
                    bad[metric] = (g, (num, den))
            ck.check("truth", f"{name}: strand audit counts and denominators", not bad, f"{bad}")

    print("== Flanking windows + BLAST (flank_junctions, build_blast_db, conservation_blast)")
    flank = 50
    for mode in MODES:
        sub = CONS_DIR[mode]
        rows = read_tsv(os.path.join(R, f"junctions/{mode}/edge_matching/conserved_non_canonical.csv"))
        want = []
        for i, r in enumerate(rows, 1):
            s, e = int(r["start"]), int(r["end"])
            want += [(r["chrom"], max(s - flank, 0), s + flank, f"junction{i}_start"),
                     (r["chrom"], max(e - flank, 0), e + flank, f"junction{i}_end")]
        bed = [tuple(l.rstrip("\n").split("\t")) for l in open(os.path.join(R, f"conservation/{sub}/conserved_junctions.bed"))]
        bed = [(c, int(s), int(e), n) for c, s, e, n in bed]
        ck.check("truth", f"{sub}: +/-{flank} bp windows around conserved junctions", bed == want, f"{bed}")
        chimp = [l.split("\t") for l in open(os.path.join(R, f"conservation/{sub}/chimp_blast_results.tsv"))]
        mouse = [l.split("\t") for l in open(os.path.join(R, f"conservation/{sub}/mouse_blast_results.tsv"))]
        q = {n for *_, n in bed}
        ck.check("truth", f"{sub}: every query hits synthetic chimp (1% divergence) with E < 1e-40",
                 {r[0].split("::")[0] for r in chimp if float(r[10]) < 1e-40} == q, f"{chimp}")
        ck.check("truth", f"{sub}: no synthetic mouse (25% divergence) hit stronger than chimp",
                 all(float(m[10]) > 1e-40 for m in mouse), f"{mouse}")

    print("== Figures and benchmarks")
    run_name = os.path.basename(os.path.normpath(R))   # figure name: GENCODE_{run_name upper}
    for f in [f"GENCODE_{run_name.upper()}.png"] + [f for m in MODES for f in mode_figures(m)]:
        p = os.path.join(args.figures, f)
        ok = os.path.exists(p) and open(p, "rb").read(8) == b"\x89PNG\r\n\x1a\n"
        ck.check("truth", f"figure {f} is a PNG", ok)
    bdir = os.path.join(args.logs, "benchmarks")
    nb = len(os.listdir(bdir)) if os.path.isdir(bdir) else 0
    ck.check("truth", "benchmark TSVs written", nb >= 10 * len(MODES), f"{nb}")

    for mode in sorted(set(ALL_MODES) - set(MODES)):
        print(f"== Deselected alignment mode: {mode}")
        present = [p for p in mode_paths(mode, R, args.figures) if os.path.exists(p)]
        ck.check("truth", f"no {mode} index, alignment, junction, conservation or figure output",
                 not present, f"{present}")
        logs = [f for f in os.listdir(args.logs) if f.startswith((f"align_{mode}_", f"hisat2_index_{mode}"))]
        ck.check("truth", f"no {mode} index/alignment job ran (logs)", not logs, f"{logs}")

    print(f"\n{ck.n_pass} checks passed, {len(ck.failures)} failed")
    for f in ck.failures:
        print("  FAILED:", f)
    sys.exit(1 if ck.failures else 0)


if __name__ == "__main__":
    main()
