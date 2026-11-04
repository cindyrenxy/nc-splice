"""Quantify unknown-strand junctions and the effect of the S.1/S.2 fixes per mode.

For each junction directory (ref/no-ref x default/edge-matching) this reports, as a
long TSV with an explicit unit and denominator on every row:

  level=all_records   filtered.out.junctions.bed, every TieCov record (no threshold)
  level=analysis_set  filtered_splice_pair_seqs.txt, records with >= min_junction_reads
                      (the set every downstream step uses)

Units are never mixed within a row:
  records           TieCov junction records (one per coordinates + strand state)
  unique_junctions  structural keys (chrom, intron_left, intron_right)
  mane_introns      unique MANE intron keys
  reads             summed junction read support

MANE matching rows (analysis_set only) use the same functions as
mane_validated_junction.py. Rows prefixed legacy_ re-implement the pre-fix logic
(minus-strand MANE bounds 2 bp inside the intron; '.' read as minus; merge on motif)
for before/after comparison only.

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

STATES = ["+", "-", "."]
COLUMNS = ["mode", "level", "subset", "metric", "unit", "numerator", "denominator", "percent"]


def read_records(path, kind):
    """[(chrom, start, end, strand, count, motif_if_plus, motif_if_minus)]"""
    out = []
    with open(path) as fh:
        if kind == "bed":
            for line in fh:
                if line.startswith("track"):
                    continue
                c, s, e, _id, n, st = line.rstrip("\n").split("\t")
                out.append((c, int(s), int(e), st, int(n), None, None))
        else:
            for r in csv.DictReader(fh, delimiter="\t"):
                a = r["attribute"]
                s = int(a.split('junction_start "')[1].split('"')[0])
                e = int(a.split('junction_end "')[1].split('"')[0])
                out.append((r["chrom"], s, e, r["strand"], int(r["count"]),
                            r["motif_if_plus"], r["motif_if_minus"]))
    return out


class Rows:
    def __init__(self):
        self.rows = []

    def add(self, mode, level, subset, metric, unit, num, den=None):
        pct = "" if not den else f"{100.0 * num / den:.2f}"
        self.rows.append([mode, level, subset, metric, unit, num, "" if den is None else den, pct])


def record_metrics(rows, mode, level, recs):
    states = {}
    reads_unknown = reads_total = 0
    for c, s, e, st, n, mp, mm in recs:
        states.setdefault((c, s, e), set()).add(st)
        reads_total += n
        if st == ".":
            reads_unknown += n
    n_keys = len(states)
    rows.add(mode, level, "all", "records_unknown_strand", "records",
             sum(1 for r in recs if r[3] == "."), len(recs))
    rows.add(mode, level, "all", "junctions_with_unknown_strand_record", "unique_junctions",
             sum(1 for v in states.values() if "." in v), n_keys)
    rows.add(mode, level, "all", "junctions_unknown_strand_only", "unique_junctions",
             sum(1 for v in states.values() if v == {"."}), n_keys)
    rows.add(mode, level, "all", "read_support_unknown_strand", "reads", reads_unknown, reads_total)
    rows.add(mode, level, "all", "junctions_multiple_strand_states", "unique_junctions",
             sum(1 for v in states.values() if len(v) > 1), n_keys)
    for combo in [{"+", "."}, {"-", "."}, {"+", "-"}, {"+", "-", "."}]:
        label = ",".join(st for st in STATES if st in combo)
        rows.add(mode, level, "all", f"junctions_strand_states_{label}", "unique_junctions",
                 sum(1 for v in states.values() if v == combo), n_keys)
    if level == "analysis_set":
        unk = {(r[0], r[1], r[2]): r for r in recs if r[3] == "."}
        canon = sum(1 for r in unk.values()
                    if r[5] in mv.CANONICAL_PAIRS or r[6] in mv.CANONICAL_PAIRS)
        rows.add(mode, level, "all", "unknown_strand_junctions_canonical_in_either_orientation",
                 "unique_junctions", canon, len(unk))


def legacy_matches(mane, recs):
    """Pre-fix mane_validated_junction.py: minus-strand MANE bounds acceptor_end /
    donor_start; observed motif '+' -> plus orientation, anything else -> minus
    orientation; merge on (chrom, start, end, motif). Returns {mane_key: [obs strands]}."""
    obs = {}
    for c, s, e, st, n, mp, mm in recs:
        obs.setdefault((c, s, e, mp if st == "+" else mm), []).append(st)
    out = {}
    for r in mane.rename(columns={"donor-acceptor": "motif"}).itertuples():
        plus = r.strand == "+"
        ls = r.donor_start if plus else r.acceptor_end
        le = r.acceptor_end if plus else r.donor_start
        hit = obs.get((r.chrom, ls, le, r.motif))
        if hit:
            out.setdefault((r.chrom, r.start, r.end), []).extend(hit)
    return out


def match_metrics(rows, mode, mane, seqs_path, recs):
    level = "analysis_set"
    obs = mv.observed_junction_table(seqs_path)
    m = mv.match_mane(mane, obs)
    mane_strands = {}
    for r in mane.itertuples():
        mane_strands.setdefault((r.chrom, r.start, r.end), set()).add(r.strand)
    legacy = legacy_matches(mane, recs)
    nc_keys = {(r.chrom, r.start, r.end) for r in mane.rename(columns={"donor-acceptor": "motif"}).itertuples()
               if r.motif not in mv.CANONICAL_PAIRS}
    mstrand = {(r.chrom, r.start, r.end): r.strand for r in mane.itertuples()}
    for subset, keys in [("all_mane", set(mane_strands)), ("non_canonical_mane", nc_keys)]:
        sub = m[[(c, s, e) in keys for c, s, e in zip(m["chrom"], m["start"], m["end"])]]
        sub = sub.drop_duplicates(subset=mv.JUNCTION_KEY)
        matched = {(c, s, e): t for c, s, e, t in
                   zip(sub["chrom"], sub["start"], sub["end"], sub["match_type"])}
        n_match = len(matched)
        rows.add(mode, level, subset, "mane_introns", "mane_introns", len(keys))
        rows.add(mode, level, subset, "mane_introns_annotated_on_both_strands", "mane_introns",
                 sum(1 for k in keys if len(mane_strands[k]) > 1), len(keys))
        rows.add(mode, level, subset, "coordinate_matches", "mane_introns", n_match, len(keys))
        for t in ["strand_confirmed", "unknown_strand", "strand_conflict"]:
            rows.add(mode, level, subset, f"match_{t}", "mane_introns",
                     sum(1 for v in matched.values() if v == t), n_match)
        rows.add(mode, level, subset, "coordinate_matches_involving_unknown_strand", "mane_introns",
                 int((sub["count_unknown_strand"] > 0).sum()), n_match)
        unk = [k for k, v in matched.items() if v == "unknown_strand"]
        rows.add(mode, level, subset, "unknown_strand_matches_mane_annotated_on_both_strands",
                 "mane_introns", sum(1 for k in unk if len(mane_strands[k]) > 1), len(unk))
        rows.add(mode, level, subset, "coordinate_matches_minus_strand_mane", "mane_introns",
                 sum(1 for k in matched if mstrand[k] == "-"), n_match)
        rows.add(mode, level, subset, "read_support_at_matches_unknown_strand", "reads",
                 int(sub["count_unknown_strand"].sum()), int(sub["count"].sum()))
        leg = {k: v for k, v in legacy.items() if k in keys}
        leg_conf = {k for k, v in leg.items() if mstrand[k] in v}
        new_conf = {k for k, v in matched.items() if v == "strand_confirmed"}
        rows.add(mode, level, subset, "legacy_coordinate_matches", "mane_introns", len(leg), len(keys))
        rows.add(mode, level, subset, "legacy_strand_confirmed", "mane_introns", len(leg_conf), len(leg))
        rows.add(mode, level, subset, "legacy_matches_retained_after_fix", "mane_introns",
                 len(set(leg) & set(matched)), len(leg))
        rows.add(mode, level, subset, "change_coordinate_matches", "mane_introns", n_match - len(leg))
        rows.add(mode, level, subset, "change_strand_confirmed", "mane_introns",
                 len(new_conf) - len(leg_conf))


def audit(modes, mane_file, min_junction_reads, out):
    mane = mv.mane_intron_table(mane_file)
    rows = Rows()
    for name, d in modes:
        bed = read_records(os.path.join(d, "filtered.out.junctions.bed"), "bed")
        seqs_path = os.path.join(d, "filtered_splice_pair_seqs.txt")
        seqs = read_records(seqs_path, "seqs")
        if any(r[4] < min_junction_reads for r in seqs):
            raise ValueError(f"{seqs_path} has records below {min_junction_reads} reads")
        rows.add(name, "analysis_set", "all", "min_junction_reads", "reads", min_junction_reads)
        record_metrics(rows, name, "all_records", bed)
        record_metrics(rows, name, "analysis_set", seqs)
        match_metrics(rows, name, mane, seqs_path, seqs)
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
                         "recorded and checked against filtered_splice_pair_seqs.txt")
    ap.add_argument("--out", required=True, help="Output TSV")
    args = ap.parse_args()
    # mane_validated_junction configures logging on import; replace its format here
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [strand_audit] %(message)s", force=True)
    modes = [tuple(m.split("=", 1)) for m in args.mode]
    log.info("analysis set = records with >= %d reads", args.min_junction_reads)
    audit(modes, args.mane_file, args.min_junction_reads, args.out)


if __name__ == "__main__":
    main()
