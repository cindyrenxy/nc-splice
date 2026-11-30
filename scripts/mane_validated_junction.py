import argparse
import logging
import os
import sys

import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [mane_validated] %(message)s")
log = logging.getLogger(__name__)

plt.rc('font', size=12)
plt.rc('axes', titlesize=16)
plt.rc('axes', labelsize=16)
plt.rc('xtick', labelsize=14)
plt.rc('ytick', labelsize=14)
plt.rc('figure', titlesize=16)

CANONICAL_PAIRS = {"GT-AG", "GC-AG", "AT-AC"}
JUNCTION_KEY = ["chrom", "start", "end"]   # structural key: (chrom, intron_left, intron_right)
AMBIGUOUS = "ambiguous"   # donor-acceptor of coordinates annotated on both strands
OUT_COLUMNS = ["chrom", "start", "end", "donor-acceptor", "strand", "transcript_id",
               "count", "xs_strand", "xs_strands", "xs_agrees_with_mane"]
# Figure titles; the alignment mode is a label only (it does not change the analysis).
TITLE = {"ref": "Edge-matching, with reference", "no_ref": "Edge-matching, no reference"}


def mane_intron_table(mane_file):
    """MANE introns from splice_sites.mane.csv with TieCov-convention bounds."""
    mane_seq = pd.read_csv(mane_file, sep='\t')
    mane_seq["donor-acceptor"] = mane_seq["donor"] + "-" + mane_seq["acceptor"]
    mane_seq["transcript_id"] = mane_seq["attribute"].str.extract(r'transcript_id\s+"([^"]+)"')
    mane_seq["donor_start"] = mane_seq["attribute"].str.extract(r'donor_start\s+"(\d+)"').astype(int)
    mane_seq["donor_end"] = mane_seq["attribute"].str.extract(r'donor_end\s+"(\d+)"').astype(int)
    mane_seq["acceptor_start"] = mane_seq["attribute"].str.extract(r'acceptor_start\s+"(\d+)"').astype(int)
    mane_seq["acceptor_end"] = mane_seq["attribute"].str.extract(r'acceptor_end\s+"(\d+)"').astype(int)

    # Intron in the TieCov junction-BED convention: [first intron base (0-based),
    # last intron base + 1). helpers.extract_pair_coordinates stores each splice-site
    # dinucleotide as a 0-based half-open window; on either strand the intron spans
    # the outer edges of the two windows, so the bounds are derived without using
    # the strand label. (Previously '-' used acceptor_end / donor_start, which is
    # 2 bp inside the intron on both sides and never matched TieCov; see S.1.)
    mane_seq["start"] = mane_seq[["donor_start", "acceptor_start"]].min(axis=1)
    mane_seq["end"] = mane_seq[["donor_end", "acceptor_end"]].max(axis=1)
    return mane_seq


def mane_junction_table(mane_seq):
    """One row per structural MANE intron (chrom, start, end), in MANE order.

    strand and donor-acceptor come from the MANE transcript (GTF column 7). The same
    coordinates in several MANE transcripts on one strand are collapsed
    (transcript_id joined by ','; the motif is identical). Coordinates annotated on
    both strands keep both ('+,-') and get donor-acceptor 'ambiguous': no strand is
    chosen, so the motif orientation is undefined."""
    rows = []
    for (chrom, start, end), g in mane_seq.groupby(JUNCTION_KEY, sort=False):
        strands = sorted(set(g["strand"]))
        rows.append({
            "chrom": chrom, "start": start, "end": end,
            "donor-acceptor": g["donor-acceptor"].iloc[0] if len(strands) == 1 else AMBIGUOUS,
            "strand": ",".join(strands),
            "transcript_id": ",".join(g["transcript_id"]),
        })
    return pd.DataFrame(rows, columns=JUNCTION_KEY + ["donor-acceptor", "strand", "transcript_id"])


def observed_junction_table(seqs_file):
    """Observed junctions from filtered_splice_pair_seqs.txt: one row per structural
    junction, read support already summed over XS states and thresholded by
    sample_analysis.py. xs_strand is the XS consensus ('+', '-' or '.')."""
    em = pd.read_csv(seqs_file, sep='\t', dtype={"xs_strand": str, "xs_strands": str})
    cols = JUNCTION_KEY + ["count", "xs_strand", "xs_strands"]
    if em.empty:
        return pd.DataFrame({c: pd.Series(dtype=int if c in ("start", "end", "count") else object)
                             for c in cols})
    em["start"] = em["attribute"].str.extract(r'junction_start\s+"(\d+)"').astype(int)
    em["end"] = em["attribute"].str.extract(r'junction_end\s+"(\d+)"').astype(int)
    return em[cols]


def match_mane(mane_junctions, obs):
    """Structural match: an observed junction matches a MANE intron when
    (chrom, start, end) are equal, whatever its HISAT2 XS strand ('+', '-', '.').
    donor-acceptor and strand are the MANE transcript's. xs_agrees_with_mane is QC
    only (XS consensus equals the MANE strand); it is not a filter."""
    m = mane_junctions.merge(obs, on=JUNCTION_KEY, how="inner")
    m["xs_agrees_with_mane"] = m["xs_strand"] == m["strand"]
    return m[OUT_COLUMNS]


def process_splice_junction_data(seqs_file, mane_file, out_csv, fig_path, title):
    """Match the junctions of one filtered_splice_pair_seqs.txt to MANE introns;
    write the MANE-matched non-canonical set to out_csv and its violin plot to fig_path."""
    mane_junctions = mane_junction_table(mane_intron_table(mane_file))
    obs = observed_junction_table(seqs_file)
    mane_validated = match_mane(mane_junctions, obs)

    ambiguous = mane_validated["donor-acceptor"] == AMBIGUOUS
    if ambiguous.any():
        log.warning("%d matched MANE introns are annotated on both strands; motif undefined, "
                    "excluded from the non-canonical set: %s", int(ambiguous.sum()),
                    mane_validated.loc[ambiguous, JUNCTION_KEY].to_dict("records"))
    conserved_non_canonical = mane_validated[
        ~ambiguous & ~mane_validated["donor-acceptor"].isin(CANONICAL_PAIRS)
    ]
    os.makedirs(os.path.dirname(out_csv) or ".", exist_ok=True)
    conserved_non_canonical.to_csv(out_csv, sep='\t', index=False)
    log.info("Wrote %s", out_csv)
    for name, df in [("all MANE", mane_validated), ("non-canonical MANE", conserved_non_canonical)]:
        log.info("%s coordinate matches: %d (xs_agrees_with_mane: %d)", name, len(df),
                 int(df["xs_agrees_with_mane"].sum()))

    conserved_selected = conserved_non_canonical[["donor-acceptor", "count"]]
    fig, ax = plt.subplots()
    sns.violinplot(x="donor-acceptor", y="count", data=conserved_selected,
                   inner="point", palette="muted")
    ax.set_xlabel("Donor-acceptor dinucleotides")
    ax.set_ylabel("Read count")
    ax.set_title(title)
    ax.set_xticks(range(len(conserved_selected["donor-acceptor"].unique())))
    ax.set_xticklabels(
        conserved_selected["donor-acceptor"].unique(), rotation=45, ha='right'
    )
    fig.tight_layout()

    os.makedirs(os.path.dirname(fig_path) or ".", exist_ok=True)
    fig.savefig(fig_path, dpi=300)
    plt.close(fig)
    log.info("Saved %s", fig_path)


def main():
    parser = argparse.ArgumentParser(
        description="Identify junctions present in both MANE and Geuvadis data (one alignment mode)."
    )
    parser.add_argument("--seqs", required=True,
                        help="filtered_splice_pair_seqs.txt of the edge-matching junctions")
    parser.add_argument("--mane-file", required=True,
                        help="splice_sites.mane.csv from mane_analysis step")
    parser.add_argument("--out-csv", required=True,
                        help="Output conserved_non_canonical.csv")
    parser.add_argument("--figure", required=True,
                        help="Output PNG (e.g. figures/v37/conserved_non_canonical_distribution_no_ref.png)")
    parser.add_argument("--alignment-mode", required=True, choices=sorted(TITLE),
                        help="Label for the figure title only")
    args = parser.parse_args()

    process_splice_junction_data(args.seqs, args.mane_file, args.out_csv, args.figure,
                                 TITLE[args.alignment_mode])


if __name__ == "__main__":
    main()
