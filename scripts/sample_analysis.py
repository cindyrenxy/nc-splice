import argparse
import functools
import logging
import os
import sys

import pandas as pd
import matplotlib.pyplot as plt
from Bio import SeqIO
from matplotlib.colors import LogNorm
import seaborn as sns

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from helpers import plot

logging.basicConfig(level=logging.INFO, format="%(asctime)s [sample_analysis] %(message)s")
log = logging.getLogger(__name__)

plt.rc('font', size=12)
plt.rc('axes', titlesize=16)
plt.rc('axes', labelsize=16)
plt.rc('xtick', labelsize=14)
plt.rc('ytick', labelsize=14)
plt.rc('figure', titlesize=16)


SEQS_HEADER = ("chrom\tstrand\tdonor\tacceptor\tcount\tattribute\t"
               "motif_if_plus\tmotif_if_minus\txs_strand\txs_strands\torientation\n")
STRANDED = ("+", "-")
UNKNOWN_STRAND = "."
STRAND_STATES = ("+", "-", ".")


@functools.lru_cache(maxsize=None)
def mane_strands(mane_sites):
    """{(chrom, start, end): MANE strand} for every MANE intron with an unambiguous
    strand (GTF column 7), keyed by structural junction. Intron bounds and the
    collapse of shared coordinates come from mane_validated_junction.py so both
    scripts use one definition; coordinates annotated on both strands are omitted."""
    import mane_validated_junction as mv  # imported here: it configures logging on import
    mj = mv.mane_junction_table(mv.mane_intron_table(mane_sites))
    mj = mj[mj["strand"].isin(STRANDED)]
    return {(c, int(s), int(e)): st for c, s, e, st in
            zip(mj["chrom"], mj["start"], mj["end"], mj["strand"])}


def extract_pair_seqs(files, min_junction_reads, mane=None):
    """Extract donor/acceptor dinucleotides from a TieCov junction BED, one row per
    structural junction (chrom, intron_left, intron_right).

    Read support: TieCov writes one record per (start, end, XS strand) and counts
    every primary read record spanning the junction once (TieBrush YC weighting),
    so a read belongs to exactly one strand record. Records of the same structural
    junction are therefore summed across XS states ('+', '-', '.') before the
    min_junction_reads threshold is applied. Counts are never combined across
    junction BEDs (alignment modes); each BED is TieBrush-merged over all samples.

    Motif orientation (strand; donor/acceptor are read in this orientation):
      orientation=mane     the junction's coordinates are a MANE intron (mane dict):
                           MANE transcript strand, whatever the XS states
      orientation=xs       otherwise, the XS consensus when it is '+' or '-'
      orientation=unknown  otherwise; strand, donor and acceptor are '.'
    xs_strand is the XS consensus ('+'/'-' when it is the only stranded state,
    else '.'); xs_strands lists the summed XS states. Both orientation candidates
    are always written (motif_if_plus / motif_if_minus)."""
    coords, ref, output = files
    mane = mane or {}
    ref_genome = SeqIO.to_dict(SeqIO.parse(ref, "fasta"))

    junctions = {}  # (chrom, start, end) -> {"ids": [...], "counts": {state: n}}; TieCov order
    with open(coords) as f:
        next(f)  # skip header
        for line in f:
            chrom, donor_start, acceptor_end, id_, count, strand = line.strip().split("\t")
            if strand not in STRAND_STATES:
                raise ValueError(f"unexpected strand {strand!r} in {coords}: {line!r}")
            j = junctions.setdefault((chrom, int(donor_start), int(acceptor_end)),
                                     {"ids": [], "counts": {}})
            j["ids"].append(id_)
            j["counts"][strand] = j["counts"].get(strand, 0) + int(count)

    with open(output, "w") as out_f:
        out_f.write(SEQS_HEADER)
        for key, j in junctions.items():
            chrom, donor_start, acceptor_end = key
            count = sum(j["counts"].values())
            if count < min_junction_reads:  # biological threshold (config: min_junction_reads)
                continue
            stranded = [st for st in STRANDED if st in j["counts"]]
            xs_strand = stranded[0] if len(stranded) == 1 else UNKNOWN_STRAND
            if key in mane:
                strand, orientation = mane[key], "mane"
            elif xs_strand in STRANDED:
                strand, orientation = xs_strand, "xs"
            else:
                strand, orientation = UNKNOWN_STRAND, "unknown"
            left = ref_genome[chrom].seq[donor_start:donor_start + 2]
            right = ref_genome[chrom].seq[acceptor_end - 2:acceptor_end]
            motif_plus = f"{left}-{right}"
            motif_minus = f"{right.reverse_complement()}-{left.reverse_complement()}"
            if strand == '+':
                donor_seq, acceptor_seq = left, right
            elif strand == '-':
                donor_seq, acceptor_seq = right.reverse_complement(), left.reverse_complement()
            else:
                donor_seq = acceptor_seq = UNKNOWN_STRAND
            xs_strands = ",".join(st for st in STRAND_STATES if st in j["counts"])

            attribute = (
                f'junction_id "{",".join(j["ids"])}"; '
                f'junction_start "{donor_start}"; '
                f'junction_end "{acceptor_end}"'
            )
            out_f.write(f"{chrom}\t{strand}\t{donor_seq}\t{acceptor_seq}\t{count}\t{attribute}"
                        f"\t{motif_plus}\t{motif_minus}\t{xs_strand}\t{xs_strands}\t{orientation}\n")


def data_processing(file):
    df = pd.read_csv(file, sep='\t')
    df["count"] = pd.to_numeric(df["count"], errors='coerce')
    # Motif frequencies are strand-specific: junctions of unknown orientation (no MANE
    # intron, no XS consensus) have no single motif and are excluded (logged here,
    # quantified by strand_audit.py). Each structural junction is one row.
    unknown = ~df["strand"].isin(STRANDED)
    if unknown.any():
        log.info("%s: excluding %d junctions of unknown orientation (%d reads) from motif frequencies",
                 file, int(unknown.sum()), int(df.loc[unknown, "count"].sum()))
    df = df[~unknown].copy()
    df["donor-acceptor"] = df["donor"] + "-" + df["acceptor"]
    df = df[df["count"] >= 5]
    result = df.groupby("donor-acceptor")["count"].sum().reset_index()
    result.columns = ["donor-acceptor", "count"]
    result = result.sort_values(by="count", ascending=False)
    result["freq"] = result["count"] / result["count"].sum() * 100
    return result


def heatmap(data, title):
    if data.empty:
        # No junctions passed the read-support filter: placeholder figure so the
        # declared output exists. Non-empty heatmaps are unchanged.
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "No junctions passed filter", ha="center", va="center",
                transform=ax.transAxes)
        ax.set_title(title)
        ax.set_ylabel("Donor Dinucleotide")
        ax.set_xlabel("Acceptor Dinucleotide")
        fig.tight_layout()
        return fig
    heatmap_data = data.pivot(index='donor', columns='acceptor', values='freq')
    fig, ax = plt.subplots()
    sns.heatmap(heatmap_data, cmap="YlGnBu", norm=LogNorm(), square=True)
    ax.tick_params(axis='y', rotation=0)
    ax.set_title(title)
    ax.set_ylabel("Donor Dinucleotide")
    ax.set_xlabel("Acceptor Dinucleotide")
    fig.tight_layout()
    return fig


def _cache_is_current(mode_dir, mane_sites=None):
    """True only if every intermediate this script writes for mode_dir exists and
    is at least as new as the junction BED it was derived from. Previously only the
    analysis CSV was checked, so a rerun after Snakemake deleted the declared
    filtered_splice_pair_seqs.txt skipped regenerating it (MissingOutputException)
    and could silently reuse results from stale junctions."""
    bed = os.path.join(mode_dir, "filtered.out.junctions.bed")
    derived = [
        os.path.join(mode_dir, "filtered_splice_pair_seqs.txt"),
        os.path.join(mode_dir, "filtered_splice_pair_analysis.csv"),
    ]
    if not all(os.path.exists(p) for p in derived):
        return False
    with open(derived[0]) as fh:  # seqs written by an older format must be regenerated
        if fh.readline() != SEQS_HEADER:
            return False
    inputs = [p for p in (bed, mane_sites) if p and os.path.exists(p)]
    newest = max((os.path.getmtime(p) for p in inputs), default=0)
    return all(os.path.getmtime(p) >= newest for p in derived)


def read_analysis_result(default_dir, em_dir, genome, min_junction_reads, mane_sites=None):
    """Extract and process junction sequences for one alignment-mode pair. MANE
    introns (mane_sites = splice_sites.mane.csv) orient matching junctions."""
    default_csv = os.path.join(default_dir, "filtered_splice_pair_analysis.csv")
    em_csv = os.path.join(em_dir, "filtered_splice_pair_analysis.csv")

    if not (_cache_is_current(default_dir, mane_sites) and _cache_is_current(em_dir, mane_sites)):
        mane = mane_strands(mane_sites) if mane_sites else {}
        default_cov_files = [
            os.path.join(default_dir, "filtered.out.junctions.bed"),
            genome,
            os.path.join(default_dir, "filtered_splice_pair_seqs.txt"),
        ]
        em_cov_files = [
            os.path.join(em_dir, "filtered.out.junctions.bed"),
            genome,
            os.path.join(em_dir, "filtered_splice_pair_seqs.txt"),
        ]
        extract_pair_seqs(default_cov_files, min_junction_reads, mane)
        extract_pair_seqs(em_cov_files, min_junction_reads, mane)

        # BUG FIX: was incorrectly reading from em_dir for default_result
        default_result = data_processing(os.path.join(default_dir, "filtered_splice_pair_seqs.txt"))
        em_result = data_processing(os.path.join(em_dir, "filtered_splice_pair_seqs.txt"))

        default_result.to_csv(default_csv, sep='\t', index=False)
        em_result.to_csv(em_csv, sep='\t', index=False)
    else:
        default_result = pd.read_csv(default_csv, sep='\t')
        em_result = pd.read_csv(em_csv, sep='\t')

    return default_result, em_result


def select_mane_type(default_dir, em_dir, default_result, em_result, mane_analysis_csv):
    """Filter to donor-acceptor pairs present in the MANE annotation."""
    mane_junctions = pd.read_csv(mane_analysis_csv, sep='\t')

    default_selected = default_result[
        default_result["donor-acceptor"].isin(mane_junctions["donor-acceptor"])
    ].sort_values(by="count", ascending=False)
    default_selected.to_csv(
        os.path.join(default_dir, "filtered_splice_pair_selected.csv"), sep='\t', index=False
    )

    em_selected = em_result[
        em_result["donor-acceptor"].isin(mane_junctions["donor-acceptor"])
    ].sort_values(by="count", ascending=False)
    em_selected.to_csv(
        os.path.join(em_dir, "filtered_splice_pair_selected.csv"), sep='\t', index=False
    )

    return default_selected, em_selected


def main():
    parser = argparse.ArgumentParser(
        description="Analyze Geuvadis junction sequences across all four alignment modes."
    )
    parser.add_argument("--ref-default-dir", required=True,
                        help="Junction dir: ref-guided / default mode")
    parser.add_argument("--ref-em-dir", required=True,
                        help="Junction dir: ref-guided / edge-matching mode")
    parser.add_argument("--no-ref-default-dir", required=True,
                        help="Junction dir: no-ref / default mode")
    parser.add_argument("--no-ref-em-dir", required=True,
                        help="Junction dir: no-ref / edge-matching mode")
    parser.add_argument("--genome", required=True,
                        help="GRCh38 reference FASTA")
    parser.add_argument("--mane-analysis", required=True,
                        help="splice_pair_analysis.csv from mane_analysis step")
    parser.add_argument("--mane-sites", required=True,
                        help="splice_sites.mane.csv from mane_analysis step: junctions at MANE "
                             "intron coordinates are oriented by the MANE transcript strand")
    parser.add_argument("--figures", required=True,
                        help="Figures output directory")
    parser.add_argument("--min-junction-reads", type=int, default=100,
                        help="Minimum junction read support (biological threshold; "
                             "config key min_junction_reads; default: 100 — do NOT "
                             "change silently, see CLAUDE.md)")
    args = parser.parse_args()

    os.makedirs(args.figures, exist_ok=True)
    log.info("min_junction_reads = %d", args.min_junction_reads)

    log.info("Processing ref alignment modes...")
    default_result, em_result = read_analysis_result(
        args.ref_default_dir, args.ref_em_dir, args.genome, args.min_junction_reads,
        args.mane_sites
    )

    log.info("Processing no-ref alignment modes...")
    default_no_ref_result, em_no_ref_result = read_analysis_result(
        args.no_ref_default_dir, args.no_ref_em_dir, args.genome, args.min_junction_reads,
        args.mane_sites
    )

    for result in [default_result, em_result, default_no_ref_result, em_no_ref_result]:
        if result.empty:  # str.split(expand=True) yields no columns on empty input
            result["donor"] = pd.Series(dtype=object)
            result["acceptor"] = pd.Series(dtype=object)
            continue
        result[["donor", "acceptor"]] = result['donor-acceptor'].str.split('-', expand=True)

    for fig_data, title, fname in [
        (default_result,       "Default mode, with reference",    "filtered_sample_heatmap_default.png"),
        (em_result,            "Edge-matching mode, with reference", "filtered_sample_heatmap_em.png"),
        (default_no_ref_result,"Default mode, no reference",      "filtered_sample_heatmap_default_no_ref.png"),
        (em_no_ref_result,     "Edge-matching mode, no reference", "filtered_sample_heatmap_em_no_ref.png"),
    ]:
        fig = heatmap(fig_data, title)
        fig.savefig(os.path.join(args.figures, fname), dpi=300)
        plt.close(fig)
        log.info("Saved %s", fname)

    log.info("Selecting MANE-validated junction types...")
    default_selected, em_selected = select_mane_type(
        args.ref_default_dir, args.ref_em_dir,
        default_result, em_result, args.mane_analysis
    )
    default_no_ref_selected, em_no_ref_selected = select_mane_type(
        args.no_ref_default_dir, args.no_ref_em_dir,
        default_no_ref_result, em_no_ref_result, args.mane_analysis
    )

    for selected, title, fname in [
        (default_selected,       "Default mode, with reference",    "filtered_sample_analysis_default.png"),
        (em_selected,            "Edge-matching mode, with reference", "filtered_sample_analysis_em.png"),
        (default_no_ref_selected,"Default mode, no reference",      "filtered_sample_analysis_default_no_ref.png"),
        (em_no_ref_selected,     "Edge-matching mode, no reference", "filtered_sample_analysis_em_no_ref.png"),
    ]:
        fig, ax = plt.subplots()
        if selected.empty:
            # helpers.plot() uses a log y-axis, which fails without data; write a
            # placeholder so the declared output exists. Non-empty plots unchanged.
            ax.text(0.5, 0.5, "No junctions passed filter", ha="center", va="center",
                    transform=ax.transAxes)
            ax.set_title(title)
            ax.set_xlabel("Donor-Acceptor Pair")
            ax.set_ylabel("Frequency")
        else:
            ax = plot(selected, ax, title)
        fig.tight_layout()
        fig.savefig(os.path.join(args.figures, fname), dpi=300)
        plt.close(fig)
        log.info("Saved %s", fname)


if __name__ == "__main__":
    main()
