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


def process_splice_junction_data(em_dir, mane_file, figures):
    em_file = os.path.join(em_dir, "filtered_splice_pair_seqs.txt")

    em = pd.read_csv(em_file, sep='\t')
    em["start"] = em["attribute"].str.extract(r'junction_start\s+"(\d+)"').astype(int)
    em["end"] = em["attribute"].str.extract(r'junction_end\s+"(\d+)"').astype(int)
    em["donor-acceptor"] = em["donor"] + "-" + em["acceptor"]

    mane_seq = mane_intron_table(mane_file)

    mane_selected = mane_seq[["chrom", "start", "end", "donor-acceptor", "strand", "transcript_id"]]
    em_selected = em[["chrom", "start", "end", "donor-acceptor", "strand", "count"]]

    mane_validated = mane_selected.merge(
        em_selected, on=["chrom", "start", "end", "donor-acceptor"], how="left"
    )
    mane_validated = mane_validated[mane_validated["count"].notna()]

    conserved_non_canonical = mane_validated[
        ~mane_validated["donor-acceptor"].isin(CANONICAL_PAIRS)
    ]
    out_csv = os.path.join(em_dir, "conserved_non_canonical.csv")
    conserved_non_canonical.to_csv(out_csv, sep='\t', index=False)
    log.info("Wrote %s", out_csv)

    conserved_selected = conserved_non_canonical[["donor-acceptor", "count"]]
    fig, ax = plt.subplots()
    sns.violinplot(x="donor-acceptor", y="count", data=conserved_selected,
                   inner="point", palette="muted")
    ax.set_xlabel("Donor-acceptor dinucleotides")
    ax.set_ylabel("Read count")
    ax.set_title(
        "Edge-matching, no reference" if "no_ref" in em_dir else "Edge-matching, with reference"
    )
    ax.set_xticks(range(len(conserved_selected["donor-acceptor"].unique())))
    ax.set_xticklabels(
        conserved_selected["donor-acceptor"].unique(), rotation=45, ha='right'
    )
    fig.tight_layout()

    suffix = "_no_ref" if "no_ref" in em_dir else ""
    fig_path = os.path.join(figures, f"conserved_non_canonical_distribution{suffix}.png")
    fig.savefig(fig_path, dpi=300)
    plt.close(fig)
    log.info("Saved %s", fig_path)


def main():
    parser = argparse.ArgumentParser(
        description="Identify junctions present in both MANE and Geuvadis data."
    )
    parser.add_argument("--em-dir", required=True,
                        help="Edge-matching junction dir (ref-guided)")
    parser.add_argument("--em-no-ref-dir", required=True,
                        help="Edge-matching junction dir (no-ref)")
    parser.add_argument("--mane-file", required=True,
                        help="splice_sites.mane.csv from mane_analysis step")
    parser.add_argument("--figures", required=True,
                        help="Figures output directory")
    args = parser.parse_args()

    os.makedirs(args.figures, exist_ok=True)

    process_splice_junction_data(args.em_dir, args.mane_file, args.figures)
    process_splice_junction_data(args.em_no_ref_dir, args.mane_file, args.figures)


if __name__ == "__main__":
    main()
