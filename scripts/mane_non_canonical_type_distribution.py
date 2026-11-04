import argparse
import logging
import os
import sys

import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [mane_non_canonical] %(message)s")
log = logging.getLogger(__name__)

plt.rc('font', size=12)
plt.rc('axes', titlesize=16)
plt.rc('axes', labelsize=16)
plt.rc('xtick', labelsize=14)
plt.rc('ytick', labelsize=14)
plt.rc('figure', titlesize=16)

CANONICAL_PAIRS = {"GT-AG", "GC-AG", "AT-AC"}


def extract_validated_junctions(mane_pairs, em_dir):
    df = pd.read_csv(os.path.join(em_dir, "filtered_splice_pair_seqs.txt"), sep="\t")
    # Motif types need an orientation: junctions at MANE intron coordinates are
    # oriented by the MANE strand, others by XS; junctions of unknown orientation
    # (sample_analysis.py writes '.' for strand/donor/acceptor) are excluded.
    unknown = ~df["strand"].isin(["+", "-"])
    if unknown.any():
        log.info("%s: excluding %d junctions of unknown orientation from motif types",
                 em_dir, int(unknown.sum()))
    df = df[~unknown].copy()
    df["donor-acceptor"] = df["donor"] + "-" + df["acceptor"]
    df = df[df["donor-acceptor"].isin(mane_pairs)]
    df_selected = df[["donor-acceptor", "count"]]

    fig, ax = plt.subplots()
    if df_selected.empty:
        # No MANE non-canonical pair types among the filtered junctions: write a
        # placeholder so the declared output exists. Non-empty plots unchanged.
        log.warning("No MANE non-canonical junction types in %s", em_dir)
        ax.text(0.5, 0.5, "No non-canonical junctions", ha="center", va="center",
                transform=ax.transAxes)
        ax.set_xlabel("Donor-acceptor dinucleotides")
        ax.set_ylabel("Read count")
        ax.set_title(
            "Edge-matching, no reference" if "no_ref" in em_dir else "Edge-matching, with reference"
        )
        fig.tight_layout()
        return fig
    sns.boxplot(x=df_selected["donor-acceptor"], y=df_selected["count"])
    ax.set_xlabel("Donor-acceptor dinucleotides")
    ax.set_ylabel("Read count")
    ax.set_title(
        "Edge-matching, no reference" if "no_ref" in em_dir else "Edge-matching, with reference"
    )
    ax.set_xticks(df_selected["donor-acceptor"], df_selected["donor-acceptor"], rotation=45)
    fig.tight_layout()
    return fig


def main():
    parser = argparse.ArgumentParser(
        description="Box plot of non-canonical splice pair read counts."
    )
    parser.add_argument("--mane-analysis", required=True,
                        help="splice_pair_analysis.csv from mane_analysis step")
    parser.add_argument("--em-dir", required=True,
                        help="Edge-matching junction dir (ref-guided)")
    parser.add_argument("--em-no-ref-dir", required=True,
                        help="Edge-matching junction dir (no-ref)")
    parser.add_argument("--figures", required=True,
                        help="Figures output directory")
    args = parser.parse_args()

    os.makedirs(args.figures, exist_ok=True)

    mane_junctions = pd.read_csv(args.mane_analysis, sep='\t')
    mane_pairs = mane_junctions["donor-acceptor"].drop_duplicates()
    mane_pairs = mane_pairs[~mane_pairs.isin(CANONICAL_PAIRS)]

    fig = extract_validated_junctions(mane_pairs, args.em_dir)
    out = os.path.join(args.figures, "non_canonical_distribution.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    log.info("Saved %s", out)

    fig = extract_validated_junctions(mane_pairs, args.em_no_ref_dir)
    out = os.path.join(args.figures, "non_canonical_distribution_no_ref.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    log.info("Saved %s", out)


if __name__ == "__main__":
    main()
