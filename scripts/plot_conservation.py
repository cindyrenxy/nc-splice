import argparse
import logging
import os

import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [plot_conservation] %(message)s")
log = logging.getLogger(__name__)

plt.rc('font', size=12)
plt.rc('axes', titlesize=16)
plt.rc('axes', labelsize=16)
plt.rc('xtick', labelsize=14)
plt.rc('ytick', labelsize=14)
plt.rc('figure', titlesize=16)


SELECTED_COLUMNS = ["junction_id", "type", "coords", "evalue", "junction_num"]


def data_processing(file):
    # blastn writes a zero-byte TSV when there are no queries or no hits.
    if os.path.getsize(file) == 0:
        log.warning("No BLAST hits in %s", file)
        return pd.DataFrame(columns=SELECTED_COLUMNS)
    score = pd.read_csv(file, sep='\t', header=None)
    score.columns = [
        "qseqid", "sseqid", "pident", "length", "mismatch",
        "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore"
    ]
    score[["junction_id", "type", "coords"]] = score["qseqid"].str.extract(
        r'(junction\d+)_(\w+)::(.+)'
    )
    selected = score[["junction_id", "type", "coords", "evalue"]].copy()
    selected["type"] = selected["type"].replace({"start": "donor", "end": "acceptor"})
    selected["junction_num"] = selected["junction_id"].str.extract(r'junction\s*(\d+)').astype(int)
    selected = selected.sort_values(by="junction_num", ascending=True)
    return selected


def plot_conservation_multi_species(cons_dir, figures, strong_threshold, moderate_threshold):
    chimp_tsv = os.path.join(cons_dir, "chimp_blast_results.tsv")
    mouse_tsv = os.path.join(cons_dir, "mouse_blast_results.tsv")

    chimp_selected = data_processing(chimp_tsv)
    mouse_selected = data_processing(mouse_tsv)
    chimp_selected["junction_id"] = chimp_selected["junction_id"].astype("category")
    mouse_selected["junction_id"] = mouse_selected["junction_id"].astype("category")

    suffix = "_no_ref" if "no_ref" in cons_dir else ""
    subtitle = ("Edge-matching mode, no reference"
                if "no_ref" in cons_dir else "Edge-matching mode, with reference")

    for selected, species, fname in [
        (chimp_selected, "Chimpanzee", f"chimp_eval{suffix}.png"),
        (mouse_selected, "Mouse", f"mouse_eval{suffix}.png"),
    ]:
        fig, ax = plt.subplots(figsize=(12, 6))
        if selected.empty:
            # Placeholder so the declared output exists; non-empty plots unchanged.
            ax.text(0.5, 0.5, "No BLAST hits", ha="center", va="center",
                    transform=ax.transAxes)
            ax.set_xlabel("Arbitrary junction number")
            fig.suptitle(f"BLAST e-value for splice site in {species}")
            ax.set_title(subtitle)
            fig.tight_layout()
            out = os.path.join(figures, fname)
            fig.savefig(out, dpi=300)
            plt.close(fig)
            log.info("Saved %s (no hits)", out)
            continue
        sns.barplot(data=selected, x="junction_num", y="evalue", hue="type")
        ax.axhline(y=strong_threshold, color='red', linestyle='--', linewidth=1,
                   label=f'E={strong_threshold}')
        ax.axhline(y=moderate_threshold, color='blue', linestyle=':', linewidth=1,
                   label=f'E={moderate_threshold}')
        ax.set_yscale("log")
        ax.set_ylabel("$log_2(E-value)$")
        ax.set_xlabel("Arbitrary junction number")
        fig.suptitle(f"BLAST e-value for splice site in {species}")
        ax.set_title(subtitle)
        ax.legend(title="Site Type")
        fig.tight_layout()
        out = os.path.join(figures, fname)
        fig.savefig(out, dpi=300)
        plt.close(fig)
        log.info("Saved %s", out)


def main():
    parser = argparse.ArgumentParser(
        description="Plot BLASTN e-values for chimp and mouse conservation."
    )
    parser.add_argument("--em-dir", required=True,
                        help="Conservation dir for ref/edge_matching (contains *_blast_results.tsv)")
    parser.add_argument("--em-no-ref-dir", required=True,
                        help="Conservation dir for no_ref/edge_matching")
    parser.add_argument("--figures", required=True,
                        help="Figures output directory")
    parser.add_argument("--strong-threshold", type=float, default=1e-40,
                        help="E-value threshold for strong conservation (default: 1e-40)")
    parser.add_argument("--moderate-threshold", type=float, default=1e-10,
                        help="E-value threshold for moderate conservation (default: 1e-10)")
    args = parser.parse_args()

    os.makedirs(args.figures, exist_ok=True)

    plot_conservation_multi_species(
        args.em_dir, args.figures, args.strong_threshold, args.moderate_threshold
    )
    plot_conservation_multi_species(
        args.em_no_ref_dir, args.figures, args.strong_threshold, args.moderate_threshold
    )


if __name__ == "__main__":
    main()
