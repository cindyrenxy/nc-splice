"""Build config/samples.tsv (one row per run, both mates) from an ENA filereport TSV.

Reproduce the input with (public metadata, ~180 KB):
  curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERP001942&result=read_run&fields=run_accession,sample_alias,read_count,base_count,fastq_bytes,fastq_md5,fastq_ftp,library_layout&format=tsv" -o ena_ERP001942.tsv

Usage:
  python scripts/make_sample_manifest.py --ena-tsv ena_ERP001942.tsv \
      --sample-prefix ERR1880 --samples 23 25 ... --out config/samples.tsv
"""
import argparse
import csv
import logging
import sys

logging.basicConfig(level=logging.INFO, format="%(asctime)s [make_sample_manifest] %(message)s")
log = logging.getLogger(__name__)

COLUMNS = ["sample", "run_accession", "sample_alias", "library_layout", "read_pairs", "bases",
           "fastq_1_url", "fastq_1_md5", "fastq_1_bytes", "fastq_2_url", "fastq_2_md5", "fastq_2_bytes"]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--ena-tsv", required=True, help="ENA filereport TSV (read_run)")
    ap.add_argument("--sample-prefix", required=True, help="e.g. ERR1880")
    ap.add_argument("--samples", required=True, nargs="+", help="sample suffixes, e.g. 23 25 28")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    rows = {r["run_accession"]: r for r in csv.DictReader(open(args.ena_tsv), delimiter="\t")}
    out = []
    for s in args.samples:
        acc = f"{args.sample_prefix}{s}"
        r = rows.get(acc)
        if r is None:
            sys.exit(f"ERROR: {acc} not found in {args.ena_tsv}")
        urls, md5s, sizes = (r[k].split(";") for k in ("fastq_ftp", "fastq_md5", "fastq_bytes"))
        if r["library_layout"] != "PAIRED" or len(urls) != 2:
            sys.exit(f"ERROR: {acc} is not a 2-file paired-end run: {r['library_layout']} {urls}")
        if not (urls[0].endswith("_1.fastq.gz") and urls[1].endswith("_2.fastq.gz")):
            sys.exit(f"ERROR: unexpected mate file names for {acc}: {urls}")
        out.append(dict(sample=s, run_accession=acc, sample_alias=r["sample_alias"],
                        library_layout=r["library_layout"], read_pairs=r["read_count"],
                        bases=r["base_count"],
                        fastq_1_url="https://" + urls[0], fastq_1_md5=md5s[0], fastq_1_bytes=sizes[0],
                        fastq_2_url="https://" + urls[1], fastq_2_md5=md5s[1], fastq_2_bytes=sizes[1]))
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    total = sum(int(r["fastq_1_bytes"]) + int(r["fastq_2_bytes"]) for r in out)
    log.info("Wrote %s: %d runs, %d files, %.1f GB", args.out, len(out), 2 * len(out), total / 1e9)


if __name__ == "__main__":
    main()
