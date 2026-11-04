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


# Figure subtitles; the alignment mode is a label only (it does not change the analysis).
SUBTITLE = {"ref": "Edge-matching mode, with reference", "no_ref": "Edge-matching mode, no reference"}


def plot_conservation_multi_species(chimp_tsv, mouse_tsv, chimp_out, mouse_out, subtitle,
                                    strong_threshold, moderate_threshold):
    chimp_selected = data_processing(chimp_tsv)
    mouse_selected = data_processing(mouse_tsv)
    chimp_selected["junction_id"] = chimp_selected["junction_id"].astype("category")
    mouse_selected["junction_id"] = mouse_selected["junction_id"].astype("category")

    for selected, species, out in [
        (chimp_selected, "Chimpanzee", chimp_out),
        (mouse_selected, "Mouse", mouse_out),
    ]:
        os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
        fig, ax = plt.subplots(figsize=(12, 6))
        if selected.empty:
            # Placeholder so the declared output exists; non-empty plots unchanged.
            ax.text(0.5, 0.5, "No BLAST hits", ha="center", va="center",
                    transform=ax.transAxes)
            ax.set_xlabel("Arbitrary junction number")
            fig.suptitle(f"BLAST e-value for splice site in {species}")
            ax.set_title(subtitle)
            fig.tight_layout()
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
        fig.savefig(out, dpi=300)
        plt.close(fig)
        log.info("Saved %s", out)


def main():
    parser = argparse.ArgumentParser(
        description="Plot BLASTN e-values for chimp and mouse conservation (one alignment mode)."
    )
    parser.add_argument("--chimp-tsv", required=True, help="chimp_blast_results.tsv (BLASTN -outfmt 6)")
    parser.add_argument("--mouse-tsv", required=True, help="mouse_blast_results.tsv (BLASTN -outfmt 6)")
    parser.add_argument("--chimp-out", required=True, help="Output PNG, e.g. figures/v37/chimp_eval_no_ref.png")
    parser.add_argument("--mouse-out", required=True, help="Output PNG, e.g. figures/v37/mouse_eval_no_ref.png")
    parser.add_argument("--alignment-mode", required=True, choices=sorted(SUBTITLE),
                        help="Label for the figure subtitle only")
    parser.add_argument("--strong-threshold", type=float, default=1e-40,
                        help="E-value threshold for strong conservation (default: 1e-40)")
    parser.add_argument("--moderate-threshold", type=float, default=1e-10,
                        help="E-value threshold for moderate conservation (default: 1e-10)")
    args = parser.parse_args()

    plot_conservation_multi_species(
        args.chimp_tsv, args.mouse_tsv, args.chimp_out, args.mouse_out,
        SUBTITLE[args.alignment_mode], args.strong_threshold, args.moderate_threshold
    )


if __name__ == "__main__":
    main()
