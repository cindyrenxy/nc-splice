# Detecting Non-Canonical Splicing Events in RNA-Seq Data

## Project Overview

A reproducible Snakemake/Docker workflow that finds non-canonical splice sites in the MANE Select
annotation, checks which of them match junctions with RNA-seq read support, and compares their
flanking sequences with the chimpanzee and mouse genomes. It started as a 2025 course project; the
2026 reanalysis corrected its junction matching, strand handling and read counting, and made it
runnable end to end from public data.

## Scientific Question

Most introns start with GT and end with AG. Here a splice site is *non-canonical* if its
donor-acceptor pair is not GT-AG, GC-AG or AT-AC. Such sites are rare in curated annotations (62 of
160,894 MANE Select v37 introns) and hard to tell apart from alignment noise. Which annotated
non-canonical introns have read support in real RNA-seq data, even when the aligner is given no
annotation, and do their flanking sequences have matches in other species?

## Workflow Overview

| Stage | What it does |
|---|---|
| Data preparation | Download 17 Geuvadis FASTQ pairs (ENA) and references (GRCh38, GENCODE v37, chimpanzee, mouse); MD5 checks |
| MANE introns | Extract MANE Select introns and their donor-acceptor pairs |
| Alignment | HISAT2, sort, index. Two independent modes: `no_ref` (genome-only index) and `ref` (annotation-guided index) |
| Junctions | TieBrush merge (default and `-E`), restriction to MANE genes, TieCov junctions, at least 100 reads |
| Matching and QC | Match to MANE introns by coordinates; strand audit |
| Sequence comparison | ±50 bp around each splice site, BLASTN against chimpanzee and mouse |

Rules: [`workflow/Snakefile`](workflow/Snakefile). Methods:
[`docs/methodology.md`](docs/methodology.md).

## Key Results

GENCODE v37, `no_ref` mode (the only mode with verified real-data results):

- 17 Geuvadis RNA-seq samples, about 472 million read pairs.
- 21 MANE-matched non-canonical splice junctions with RNA-seq read support under the corrected analysis.
- Applying the historical 2025 matching rules to the same data reproduces the original 7 matches exactly;
  the other 14 are annotated introns that the old rules missed, not new junctions.
- Dockerized Snakemake workflow executed on AWS EC2.
- Full-scale no-ref run in about 3.5 hours, excluding previously prepared indexes and BLAST databases.

![Donor-acceptor dinucleotide frequencies](results_snapshot/v37_no_ref/figures/filtered_sample_heatmap_em_no_ref.png)

*Read-weighted frequency (%, log color scale) of each donor-acceptor pair among junctions with at
least 100 reads, 17 samples, no-ref alignment, TieBrush edge-matching mode. GT-AG accounts for 99.16 %
of reads; blank cells were not observed.*

Full results and the comparison with 2025: [`docs/no_ref_results_v37.md`](docs/no_ref_results_v37.md).

## Reproducibility & Quick Start

**Requirements (no-ref, all 17 samples):**

- Linux with Docker. The image holds only software: a pinned conda environment plus TieBrush/TieCov 0.0.7.
- About 300 GB of disk for FASTQs, references, indexes, BAMs and outputs.
- 64 GB RAM and 16 cores recommended (the recorded run used an `m6i.4xlarge`).
- A writable `/data` for the FASTQs (`fastq_dir: /data/geuvadis/fastq` in `config/config.yaml`; change it
  if needed). Everything else is written below the repository, so keep the clone on the same large disk.

```bash
# 1. Software, from the repository root
sudo mkdir -p /data && sudo chown "$(id -u):$(id -g)" /data
docker build -t nc-splice:dev .
ncs() { docker run --rm -i -v "$PWD:/work" -v /data:/data --user "$(id -u):$(id -g)" nc-splice:dev "$@"; }
ncs bash shell/check_tools.sh

# 2. Inputs (MD5-checked), then genome-only index and BLAST databases
ncs snakemake download --configfile config/config.yaml --cores 4 --resources downloads=4
ncs snakemake indexes  --configfile config/config.yaml --config 'alignment_modes=[no_ref]' --cores 8

# 3. No-ref analysis (add -n for a dry run; --rerun-incomplete after an interruption)
ncs snakemake --configfile config/config.yaml --config 'alignment_modes=[no_ref]' \
    --cores 16 --resources mem_mb=60000 downloads=4

# 4. Validate the outputs and compare with the tracked results
ncs python3 tests/check_real_run.py --run v37 --mode no_ref --other-mode-absent
diff results/v37/junctions/no_ref/edge_matching/conserved_non_canonical.csv \
     results_snapshot/v37_no_ref/junctions/no_ref/edge_matching/conserved_non_canonical.csv
```

Put targets (`download`, `indexes`) before `--config`, and always pass `--configfile` with `--config`.
Without `alignment_modes=[no_ref]` the workflow also builds the annotation-guided index, which needs
about 200 GB of RAM. Thresholds are in `config/config.yaml`. To run this on EC2, see the
[AWS runbook](docs/aws_no_ref_runbook.md).

### Testing

No real data needed:

```bash
docker run --rm -v "$PWD:/work" nc-splice:dev python -m unittest discover -s tests/unit
docker run --rm -v "$PWD:/work" nc-splice:dev bash tests/run_synthetic_test.sh     # full workflow on a synthetic genome
(cd results_snapshot/v37_no_ref && md5sum -c MD5SUMS)                              # tracked results
```

## Repository Structure

| Path | Contents |
|---|---|
| `workflow/`, `scripts/`, `shell/` | Snakemake workflow, Python analysis, shell helpers |
| `config/` | Run configurations (`config.yaml` = v37, `config.v42.yaml`, synthetic test) and the sample manifest `samples.tsv` |
| `envs/`, `Dockerfile` | Pinned environment, per-architecture lock files, image |
| `tests/` | Unit tests, synthetic-genome integration test, real-run invariant checks |
| `results_snapshot/v37_no_ref/` | Tracked final tables, BLAST results and figures, with `MD5SUMS` |
| `docs/` | Methods, results, errata, AWS runbook |
| `data/`, `results/`, `figures/`, `logs/` | Created by runs; not tracked |

`run_pipeline.sh` is a linear alternative that always runs both alignment modes.

## Documentation

| Document | Contents |
|---|---|
| [`docs/methodology.md`](docs/methodology.md) | Coordinates, read support, strand handling, QC, output fields |
| [`docs/no_ref_results_v37.md`](docs/no_ref_results_v37.md) | Results, provenance, comparison with 2025, limitations |
| [`results_snapshot/v37_no_ref/`](results_snapshot/v37_no_ref/README.md) | Snapshot contents and checksums |
| [`docs/report_errata_2025.md`](docs/report_errata_2025.md) | Which 2025 conclusions hold, change, or are untested |
| [`docs/aws_no_ref_runbook.md`](docs/aws_no_ref_runbook.md) | Running, archiving and restoring on AWS |

## Current Scope & Limitations

- **Verified:** GENCODE v37, `no_ref`. `ref` mode and GENCODE v42 are implemented but have not been
  run on real data with the corrected workflow; 2025 ref-mode results predate the corrections.
- **"MANE-matched"** means that the coordinates equal an annotated MANE intron and at least 100 reads
  (pooled over samples) support the junction. It is not experimental validation.
- **Sequence comparison:** BLASTN ran as megablast, without a control set of canonical introns. A missing
  mouse hit does not show that a site is not conserved, and chimpanzee similarity does not show function
  (S.12, S.13).
- Other open items: strand disagreement at two junctions (S.11) and one sample with a lower alignment rate (S.14).
  All codes: [limitations](docs/no_ref_results_v37.md#4-documented-limitations-not-investigated-further).
