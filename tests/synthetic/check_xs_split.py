"""Check structural read-support aggregation on a TieCov BED whose junctions are
split across XS states (built by tests/run_synthetic_test.sh step 9b: XS removed
from every second read of the ref-mode BAMs, then real tiebrush -E + tiecov).

Usage: python tests/synthetic/check_xs_split.py DIR
  DIR/em/filtered.out.junctions.bed must exist; seqs/conserved files are written there.
Exit status 0 only if every check passes.
"""
import json
import os
import sys

import pandas as pd

sys.path.insert(0, "scripts")
import mane_validated_junction as mv  # noqa: E402
import sample_analysis as sa  # noqa: E402

THRESHOLD = 100


def main():
    d = os.path.join(sys.argv[1], "em")
    exp = json.load(open("tests/synthetic/data/expected.json"))
    J = {(j["chrom"], j["start0"], j["end"]): j for j in exp["junctions"]}
    bed = {}
    with open(os.path.join(d, "filtered.out.junctions.bed")) as fh:
        for line in fh:
            if line.startswith("track"):
                continue
            c, s, e, _id, n, st = line.rstrip("\n").split("\t")
            bed.setdefault((c, int(s), int(e)), {})[st] = int(n)

    failures = []

    def check(name, ok, detail=""):
        print(f"  {'PASS' if ok else 'FAIL'}  {name}" + (f"  -- {detail}" if not ok else ""))
        if not ok:
            failures.append(name)

    split = {k for k, v in bed.items() if len(v) > 1}
    check("tiecov records sum to the designed support per structural junction",
          set(bed) == set(J) and all(sum(v.values()) == J[k]["total_support"] for k, v in bed.items()),
          f"{bed}")
    check("junctions are split across XS states with every record below the threshold",
          len(split) >= 10 and all(max(bed[k].values()) < THRESHOLD for k in split),
          f"{len(split)} split")

    seqs = os.path.join(d, "filtered_splice_pair_seqs.txt")
    mane_sites = "results/synthetic/mane/splice_sites.mane.csv"
    sa.extract_pair_seqs([os.path.join(d, "filtered.out.junctions.bed"),
                          "tests/synthetic/data/genome.fa", seqs], THRESHOLD, sa.mane_strands(mane_sites))
    obs = mv.observed_junction_table(seqs)
    got = {(r.chrom, r.start, r.end): r for r in obs.itertuples()}
    want = {k for k, j in J.items() if j["total_support"] >= THRESHOLD}
    check("summed support >= 100 kept, < 100 dropped (no record reaches 100 alone)",
          set(got) == want, f"missing {want - set(got)}, extra {set(got) - want}")
    check("one row per structural junction with summed count",
          all(r.count == J[k]["total_support"] for k, r in got.items()))
    oriented = pd.read_csv(seqs, sep="\t")
    mane_rows = oriented[oriented.orientation == "mane"]
    check("split MANE junctions oriented by MANE strand with the designed motif",
          len(mane_rows) == sum(1 for k, j in J.items() if k in got and j["annotated"] and j["mane_transcript"])
          and all(f"{r.donor}-{r.acceptor}" == J[(r.chrom, int(r.attribute.split('junction_start "')[1].split('"')[0]),
                                                   int(r.attribute.split('junction_end "')[1].split('"')[0]))]["motif"]
                  for r in mane_rows.itertuples()), f"{mane_rows}")

    mv.process_splice_junction_data(seqs, mane_sites, os.path.join(d, "conserved_non_canonical.csv"),
                                    os.path.join(sys.argv[1], "fig", "conserved.png"), mv.TITLE["ref"])
    rows = pd.read_csv(os.path.join(d, "conserved_non_canonical.csv"), sep="\t")
    cons = {(r.chrom, r.start, r.end) for r in rows.itertuples()}
    want_c = {(j["chrom"], j["start0"], j["end"]) for j in exp["junctions"] if j["expected_conserved_correct"]}
    check("MANE-matched non-canonical set unchanged by the XS split",
          cons == want_c and all(r.count == 140 for r in rows.itertuples()), f"{rows}")

    print(f"xs-split: {len(failures)} check(s) failed" if failures else "xs-split: all checks passed")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
