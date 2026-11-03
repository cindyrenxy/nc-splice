import argparse
import csv
import logging
import os

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [flank_junctions] %(message)s")
log = logging.getLogger(__name__)


def flank(input_csv, output_bed, flank_bp):
    """Write a BED file with ±flank_bp windows around each junction's donor and acceptor."""
    os.makedirs(os.path.dirname(output_bed) or '.', exist_ok=True)

    n_written = 0
    with open(input_csv) as infile, open(output_bed, "w") as outfile:
        reader = csv.DictReader(infile, delimiter="\t")
        for i, row in enumerate(reader, 1):
            chrom = row["chrom"]
            start = int(row["start"])
            end = int(row["end"])

            # donor site BED region: [start - flank_bp, start + flank_bp)
            outfile.write(
                f"{chrom}\t{max(start - flank_bp, 0)}\t{start + flank_bp}"
                f"\tjunction{i}_start\n"
            )

            # acceptor site BED region: [end - flank_bp, end + flank_bp)
            outfile.write(
                f"{chrom}\t{max(end - flank_bp, 0)}\t{end + flank_bp}"
                f"\tjunction{i}_end\n"
            )
            n_written = i

    # An empty input (no conserved non-canonical junctions) yields an empty BED;
    # downstream bedtools/blastn handle empty input and produce empty results.
    log.info("Wrote %d junction pairs to %s", n_written, output_bed)


def main():
    parser = argparse.ArgumentParser(
        description="Generate flanking BED regions around conserved non-canonical junctions."
    )
    parser.add_argument("--em-csv", required=True,
                        help="conserved_non_canonical.csv for ref/edge_matching mode")
    parser.add_argument("--em-out", required=True,
                        help="Output BED path (e.g. results/v37/conservation/em/conserved_junctions.bed)")
    parser.add_argument("--em-no-ref-csv", required=True,
                        help="conserved_non_canonical.csv for no_ref/edge_matching mode")
    parser.add_argument("--em-no-ref-out", required=True,
                        help="Output BED path for no-ref mode")
    parser.add_argument("--flank", type=int, default=50,
                        help="Flanking window in bp around each splice site (default: 50)")
    args = parser.parse_args()

    log.info("Flanking ref/edge_matching junctions (flank=%d bp)...", args.flank)
    flank(args.em_csv, args.em_out, args.flank)

    log.info("Flanking no_ref/edge_matching junctions (flank=%d bp)...", args.flank)
    flank(args.em_no_ref_csv, args.em_no_ref_out, args.flank)


if __name__ == "__main__":
    main()
