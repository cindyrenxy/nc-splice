import argparse
import logging
import os
import sys

import pandas as pd
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from helpers import extract_pair_coordinates, extract_pair_seqs, data_processing, plot

logging.basicConfig(level=logging.INFO, format="%(asctime)s [mane_analysis] %(message)s")
log = logging.getLogger(__name__)

plt.rc('font', size=12)
plt.rc('axes', titlesize=16)
plt.rc('axes', labelsize=16)
plt.rc('xtick', labelsize=14)
plt.rc('ytick', labelsize=14)
plt.rc('figure', titlesize=16)


def run(mane_gtf, genome, outdir, figures, run_name):
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(figures, exist_ok=True)

    analysis_csv = os.path.join(outdir, "splice_pair_analysis.csv")

    if not os.path.exists(analysis_csv):
        log.info("Extracting splice pair coordinates from %s", mane_gtf)
        coords = extract_pair_coordinates(mane_gtf)

        coords_bed = os.path.join(outdir, "splice_coords.mane.bed")
        coords.to_csv(coords_bed, sep='\t', index=False)
        log.info("Wrote %s", coords_bed)

        sites_csv = os.path.join(outdir, "splice_sites.mane.csv")
        extract_pair_seqs([coords_bed, genome, sites_csv])
        log.info("Wrote %s", sites_csv)

        result = data_processing(sites_csv)
        result.to_csv(analysis_csv, sep='\t', index=False)
        log.info("Wrote %s", analysis_csv)
    else:
        log.info("Loading cached %s", analysis_csv)
        result = pd.read_csv(analysis_csv, sep='\t')

    fig, ax = plt.subplots()
    ax = plot(result, ax, f"GENCODE {run_name.upper()}")
    fig.tight_layout()

    fig_path = os.path.join(figures, f"GENCODE_{run_name.upper()}.png")
    fig.savefig(fig_path, dpi=300)
    log.info("Saved figure %s", fig_path)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(
        description="Classify MANE splice-pair dinucleotides and plot frequency."
    )
    parser.add_argument("--mane-gtf", required=True,
                        help="MANE-filtered GTF (output of prepare_mane.sh)")
    parser.add_argument("--genome", required=True,
                        help="GRCh38 reference FASTA")
    parser.add_argument("--outdir", required=True,
                        help="Output directory (e.g. results/v37/mane)")
    parser.add_argument("--figures", required=True,
                        help="Figures directory (e.g. figures/v37)")
    parser.add_argument("--run-name", default="v37",
                        help="Run identifier used for figure naming (default: v37)")
    args = parser.parse_args()
    run(args.mane_gtf, args.genome, args.outdir, args.figures, args.run_name)


if __name__ == "__main__":
    main()
