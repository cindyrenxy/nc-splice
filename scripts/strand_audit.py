"""QC of XS strand states, structural read-support aggregation and MANE matching.

For each junction directory (ref/no-ref x default/edge-matching) this writes a long
TSV with an explicit unit and denominator on every row:

  level=all_records   filtered.out.junctions.bed: every TieCov record, one per
                      (chrom, start, end, XS strand), no threshold
  level=analysis_set  filtered_splice_pair_seqs.txt: one row per structural junction
                      (chrom, start, end), support summed over XS states, >= threshold

Units are never mixed within a row:
  records           TieCov junction records
  unique_junctions  structural junctions (chrom, intron_left, intron_right)
  mane_introns      unique MANE intron coordinates
  reads             summed junction read support

MANE rows (analysis_set only) use the matching functions of mane_validated_junction.py.
Rows prefixed legacy_ re-implement the pre-2026-11-03 logic (per-record threshold;
minus-strand MANE bounds 2 bp inside the intron; '.' read as minus; merge on motif)
for before/after comparison only. XS strand is QC information, not a filter.

Usage:
  python scripts/strand_audit.py --mode ref_em=results/v37/junctions/ref/edge_matching \\
      [--mode NAME=DIR ...] --mane-file results/v37/mane/splice_sites.mane.csv \\
      --min-junction-reads 100 --out results/v37/junctions/strand_audit.tsv
"""
import argparse
import csv
import logging
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mane_validated_junction as mv

log = logging.getLogger(__name__)

COLUMNS = ["mode", "level", "subset", "metric", "unit", "numerator", "denominator", "percent"]


def read_bed(path):
    """{(chrom, start, end): {xs_strand: count}} from a TieCov junction BED."""
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("track"):
                continue
            c, s, e, _id, n, st = line.rstrip("\n").split("\t")
            states = out.setdefault((c, int(s), int(e)), {})
            states[st] = states.get(st, 0) + int(n)
    return out


def read_seqs(path):
    """{(chrom, start, end): row} from filtered_splice_pair_seqs.txt."""
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            a = r["attribute"]
            s = int(a.split('junction_start "')[1].split('"')[0])
            e = int(a.split('junction_end "')[1].split('"')[0])
            out[(r["chrom"], s, e)] = r
    return out


class Rows:
    def __init__(self):
        self.rows = []

    def add(self, mode, level, subset, metric, unit, num, den=None):
        pct = "" if not den else f"{100.0 * num / den:.2f}"
        self.rows.append([mode, level, subset, metric, unit, num, "" if den is None else den, pct])


def record_metrics(rows, mode, bed, threshold):
    lvl = "all_records"
    n_rec = sum(len(v) for v in bed.values())
    reads = sum(sum(v.values()) for v in bed.values())
    rows.add(mode, lvl, "all", "records_xs_unknown", "records",
             sum(1 for v in bed.values() if "." in v), n_rec)
    rows.add(mode, lvl, "all", "junctions_with_xs_unknown_record", "unique_junctions",
             sum(1 for v in bed.values() if "." in v), len(bed))
    rows.add(mode, lvl, "all", "read_support_xs_unknown", "reads",
             sum(v.get(".", 0) for v in bed.values()), reads)
    rows.add(mode, lvl, "all", "junctions_split_across_xs_states", "unique_junctions",
             sum(1 for v in bed.values() if len(v) > 1), len(bed))
    rows.add(mode, lvl, "all", "junctions_with_both_xs_plus_and_minus", "unique_junctions",
             sum(1 for v in bed.values() if "+" in v and "-" in v), len(bed))
    passing = [v for v in bed.values() if sum(v.values()) >= threshold]
    rows.add(mode, lvl, "all", "junctions_passing_threshold", "unique_junctions",
             len(passing), len(bed))
    rows.add(mode, lvl, "all", "junctions_passing_only_when_xs_states_summed", "unique_junctions",
             sum(1 for v in passing if max(v.values()) < threshold), len(passing))


def analysis_metrics(rows, mode, seqs):
    lvl = "analysis_set"
    total_reads = sum(int(r["count"]) for r in seqs.values())
    for o in ("mane", "xs", "unknown"):
        sel = [r for r in seqs.values() if r["orientation"] == o]
        rows.add(mode, lvl, "all", f"junctions_motif_orientation_{o}", "unique_junctions",
                 len(sel), len(seqs))
        rows.add(mode, lvl, "all", f"read_support_motif_orientation_{o}", "reads",
                 sum(int(r["count"]) for r in sel), total_reads)
    no_cons = [r for r in seqs.values() if r["xs_strand"] not in ("+", "-")]
    rows.add(mode, lvl, "all", "junctions_without_xs_consensus", "unique_junctions",
             len(no_cons), len(seqs))
    rows.add(mode, lvl, "all", "read_support_without_xs_consensus", "reads",
             sum(int(r["count"]) for r in no_cons), total_reads)
    unknown_only = [r for r in no_cons if r["xs_strands"] == "."]
    rows.add(mode, lvl, "all", "xs_unknown_only_junctions_canonical_in_either_orientation",
             "unique_junctions",
             sum(1 for r in unknown_only if r["motif_if_plus"] in mv.CANONICAL_PAIRS
                 or r["motif_if_minus"] in mv.CANONICAL_PAIRS), len(unknown_only))


def legacy_matches(mane_rows, bed, seqs, threshold):
    """Pre-fix matching: TieCov records thresholded individually; observed motif
    '+' -> plus orientation, anything else -> minus orientation; minus-strand MANE
    bounds acceptor_end / donor_start; merge on (chrom, start, end, motif).
    Returns the set of matched MANE structural keys."""
    obs = set()
    for key, states in bed.items():
        for st, n in states.items():
            if n >= threshold and key in seqs:   # record >= T implies junction sum >= T
                r = seqs[key]
                obs.add((*key, r["motif_if_plus"] if st == "+" else r["motif_if_minus"]))
    out = set()
    for r in mane_rows.rename(columns={"donor-acceptor": "motif"}).itertuples():
        plus = r.strand == "+"
        ls = r.donor_start if plus else r.acceptor_end
        le = r.acceptor_end if plus else r.donor_start
        if (r.chrom, ls, le, r.motif) in obs:
            out.add((r.chrom, r.start, r.end))
    return out


def match_metrics(rows, mode, mane_rows, mane_junctions, seqs_path, bed, seqs, threshold):
    lvl = "analysis_set"
    m = mv.match_mane(mane_junctions, mv.observed_junction_table(seqs_path))
    legacy = legacy_matches(mane_rows, bed, seqs, threshold)

    def keys(df):
        return {(c, s, e) for c, s, e in zip(df["chrom"], df["start"], df["end"])}

    nc = mane_junctions[(mane_junctions["donor-acceptor"] != mv.AMBIGUOUS)
                        & ~mane_junctions["donor-acceptor"].isin(mv.CANONICAL_PAIRS)]
    for subset, mj in [("all_mane", mane_junctions), ("non_canonical_mane", nc)]:
        k = keys(mj)
        sub = m[[key in k for key in zip(m["chrom"], m["start"], m["end"])]]
        n = len(mj)
        rows.add(mode, lvl, subset, "mane_introns", "mane_introns", n)
        rows.add(mode, lvl, subset, "mane_introns_in_multiple_transcripts", "mane_introns",
                 int(mj["transcript_id"].str.contains(",").sum()), n)
        rows.add(mode, lvl, subset, "mane_introns_annotated_on_both_strands", "mane_introns",
                 int((mj["strand"] == "+,-").sum()), n)
        rows.add(mode, lvl, subset, "coordinate_matches", "mane_introns", len(sub), n)
        rows.add(mode, lvl, subset, "coordinate_matches_minus_strand_mane", "mane_introns",
                 int((sub["strand"] == "-").sum()), len(sub))
        rows.add(mode, lvl, subset, "coordinate_matches_xs_agrees_with_mane", "mane_introns",
                 int(sub["xs_agrees_with_mane"].sum()), len(sub))
        leg = legacy & k
        rows.add(mode, lvl, subset, "legacy_coordinate_matches", "mane_introns", len(leg), n)
        rows.add(mode, lvl, subset, "legacy_matches_retained_after_fix", "mane_introns",
                 len(leg & keys(sub)), len(leg))
        rows.add(mode, lvl, subset, "change_coordinate_matches", "mane_introns", len(sub) - len(leg))


def audit(modes, mane_file, min_junction_reads, out):
    mane_rows = mv.mane_intron_table(mane_file)
    mane_junctions = mv.mane_junction_table(mane_rows)
    rows = Rows()
    for name, d in modes:
        bed = read_bed(os.path.join(d, "filtered.out.junctions.bed"))
        seqs_path = os.path.join(d, "filtered_splice_pair_seqs.txt")
        seqs = read_seqs(seqs_path)
        if any(int(r["count"]) < min_junction_reads for r in seqs.values()):
            raise ValueError(f"{seqs_path} has junctions below {min_junction_reads} reads")
        rows.add(name, "analysis_set", "all", "min_junction_reads", "reads", min_junction_reads)
        record_metrics(rows, name, bed, min_junction_reads)
        analysis_metrics(rows, name, seqs)
        match_metrics(rows, name, mane_rows, mane_junctions, seqs_path, bed, seqs,
                      min_junction_reads)
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(COLUMNS)
        w.writerows(rows.rows)
    log.info("Wrote %d metrics to %s", len(rows.rows), out)
    return rows.rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--mode", action="append", required=True,
                    help="NAME=DIR junction directory (repeatable), e.g. ref_em=results/v37/junctions/ref/edge_matching")
    ap.add_argument("--mane-file", required=True, help="splice_sites.mane.csv")
    ap.add_argument("--min-junction-reads", type=int, required=True,
                    help="Threshold used by sample_analysis.py (config min_junction_reads); "
                         "checked against filtered_splice_pair_seqs.txt")
    ap.add_argument("--out", required=True, help="Output TSV")
    args = ap.parse_args()
    # mane_validated_junction configures logging on import; replace its format here
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [strand_audit] %(message)s", force=True)
    modes = [tuple(m.split("=", 1)) for m in args.mode]
    audit(modes, args.mane_file, args.min_junction_reads, args.out)


if __name__ == "__main__":
    main()
