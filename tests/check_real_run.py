"""Read-only invariant checks on the outputs of a real-data run (pilot or full),
one alignment mode. No ground truth exists for real data, so this checks the
pipeline's own definitions (S.1, S.8, S.9, S.10) rather than expected values:

  * every row of filtered_splice_pair_seqs.txt is one structural junction
    (chrom, start, end) with count >= min_junction_reads, and count equals the
    sum of that junction's TieCov records (all XS states) in the junction BED;
  * orientation is one of mane / xs / unknown;
  * every junction at an unambiguous MANE intron is oriented 'mane', with the MANE
    strand and the MANE donor-acceptor motif read from the genome (S.8);
  * outputs of the other alignment mode do not exist (when it was deselected).

Prints a summary per TieBrush style, including MANE-intron matches on the minus
strand (S.1: 0 would indicate a regression). Exit status 1 if an invariant fails.

Usage (repo root, inside the nc-splice image):
  python3 tests/check_real_run.py --run pilot1 --mode no_ref [--other-mode-absent]
"""
import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, "scripts")
import mane_validated_junction as mv  # noqa: E402

KEY = ["chrom", "start", "end"]
ORIENTATIONS = {"mane", "xs", "unknown"}


def check_style(run, mode, style, mane, threshold):
    d = f"results/{run}/junctions/{mode}/{style}"
    s = pd.read_csv(f"{d}/filtered_splice_pair_seqs.txt", sep="\t")
    s["start"] = s["attribute"].str.extract(r'junction_start "(\d+)"')[0].astype(int)
    s["end"] = s["attribute"].str.extract(r'junction_end "(\d+)"')[0].astype(int)
    bed_path = f"{d}/filtered.out.junctions.bed"
    with open(bed_path) as fh:
        has_track = fh.readline().startswith("track")
    bed = pd.read_csv(bed_path, sep="\t", header=None, skiprows=1 if has_track else 0,
                      names=KEY + ["id", "n", "xs"], dtype={"chrom": str, "xs": str})
    summed = bed.groupby(KEY)["n"].sum()
    idx = s.set_index(KEY).index
    m = s.merge(mane, on=KEY, suffixes=("", "_mane"))
    motif_ok = ((m["orientation"] == "mane") & (m["strand"] == m["strand_mane"])
                & (m["donor"] + "-" + m["acceptor"] == m["donor-acceptor"]))
    checks = {
        "one row per structural junction": not s.duplicated(KEY).any(),
        f"all counts >= {threshold}": bool((s["count"] >= threshold).all()),
        "count == sum of TieCov records (all XS states)":
            bool((s["count"].to_numpy() == summed.reindex(idx).to_numpy()).all()),
        "orientation in mane/xs/unknown": set(s["orientation"]) <= ORIENTATIONS,
        "MANE-intron junctions oriented by MANE strand and motif": bool(motif_ok.all()),
    }
    print(f"{mode}/{style}: {len(bed)} TieCov records, {len(summed)} structural junctions, "
          f"{len(s)} with >= {threshold} reads; MANE-intron matches {len(m)} "
          f"(minus strand {int((m['strand_mane'] == '-').sum())}); "
          f"orientation {s['orientation'].value_counts().to_dict()}")
    for name, ok in checks.items():
        print(f"  {'PASS' if ok else 'FAIL'}  {name}")
    return [f"{style}: {n}" for n, ok in checks.items() if not ok]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run", required=True, help="run_name (results/{run}/...)")
    ap.add_argument("--mode", required=True, choices=["ref", "no_ref"])
    ap.add_argument("--min-junction-reads", type=int, default=100)
    ap.add_argument("--other-mode-absent", action="store_true",
                    help="also require that no output of the other alignment mode exists")
    args = ap.parse_args()

    mj = mv.mane_junction_table(mv.mane_intron_table(f"results/{args.run}/mane/splice_sites.mane.csv"))
    mane = mj[mj["strand"].isin(["+", "-"])]
    failures = []
    for style in ("default", "edge_matching"):
        failures += check_style(args.run, args.mode, style, mane, args.min_junction_reads)
    if args.other_mode_absent:
        other = "ref" if args.mode == "no_ref" else "no_ref"
        paths = [f"results/{args.run}/alignment/{other}", f"results/{args.run}/alignment/{other}_sorted",
                 f"results/{args.run}/junctions/{other}",
                 f"results/{args.run}/conservation/{'em' if other == 'ref' else 'em_no_ref'}"]
        if other == "ref":
            paths.append(f"results/{args.run}/alignment/hisat2_index_ref")
        present = [p for p in paths if os.path.exists(p)]
        print(f"  {'PASS' if not present else 'FAIL'}  no {other} outputs" + (f": {present}" if present else ""))
        if present:
            failures.append(f"{other} outputs present")
    print("all checks passed" if not failures else f"FAILED: {failures}")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
