# Detecting Non-Canonical Splicing Events in RNA-Seq Data

## Overview

Most introns are spliced at GT-AG dinucleotides; a small fraction use other donor-acceptor pairs.
This project identifies non-canonical splice sites (any pair other than GT-AG, GC-AG and AT-AC)
in the MANE Select annotation (GENCODE), tests which of them are supported by RNA-seq reads from
17 Geuvadis samples aligned with HISAT2, and measures the conservation of the supported sites in
chimpanzee and mouse with BLASTN.

Implementation details that matter for reproducibility (coordinate conventions, read-support
aggregation, strand handling, QC definitions) are in [`docs/methodology.md`](docs/methodology.md).

## Status

| Stage | State | Record |
|---|---|---|
| GENCODE v37, **no-ref** (genome-only index), 17 samples | **Final** (run 2026-11-07, commit `c24ac61`; conservation-plot labels corrected in `6965ccf`) | [`docs/no_ref_results_v37.md`](docs/no_ref_results_v37.md) |
| Corrections to the 2025 report | Replacement text ready | [`docs/report_errata_2025.md`](docs/report_errata_2025.md) |
| GENCODE v37, **ref** (annotation-guided index) | Not run with the current workflow; the 2025 ref results predate the strand and threshold fixes | optional, see below |
| GENCODE v42 | Not run | optional |

No-ref findings: 21 MANE non-canonical introns are supported by at least 100 reads (7 AT-AT,
5 AT-AG, 3 GT-AT, 3 GT-GG, 1 AT-AA, 1 TT-AG, 1 GT-TG). All 21 are conserved in chimpanzee (97–100 %
identity, identical splice dinucleotides); in mouse only 10 have any BLASTN match, none below
E = 1e-40, and one (USP21, AT-AG) keeps its full non-canonical pair.

Optional follow-up, separate from the finished no-ref stage: the ref-mode analysis (needs the
~200 GB RAM annotation-guided index or the historical `hg38c_gencode.v37` index), the v42 run,
S.11 (XS/MANE strand disagreement at two GT-AT junctions) and S3 housekeeping. Details:
[`docs/no_ref_results_v37.md`](docs/no_ref_results_v37.md#5-remaining-work-optional-outside-the-finalized-no-ref-stage).
Inputs, BAMs and outputs of the no-ref run are archived in `s3://nc-splice/nc-splice/`
([runbook status](docs/aws_no_ref_runbook.md#status-of-the-v37-no-ref-run-completed)).

## Workflow

One Snakemake workflow ([`workflow/Snakefile`](workflow/Snakefile)) runs every stage, from public
raw data to figures:

| Stage | What it does | Main rules |
|---|---|---|
| Data preparation | Download the 17 FASTQ pairs (ENA) and the references (GRCh38, GENCODE GTF, chimp, mouse), with MD5 checks | `download_fastq`, `verify_fastq_md5`, `download_{genome,annotation,chimp,mouse}` |
| Indexes | HISAT2 index per alignment mode; BLAST databases for chimp and mouse | `build_index_ref`, `build_index_no_ref`, `build_blast_db` |
| MANE | MANE Select introns and their donor-acceptor motifs from the GTF | `prepare_mane`, `mane_analysis` |
| Alignment | HISAT2 paired-end alignment, sorting, indexing | `align`, `sort_bam`, `write_bam_list` |
| Junctions | TieBrush merge of all samples (default and `-E`), MANE-gene filter, TieCov junction BED | `extract_junctions` |
| Junction analysis | Read-support threshold, motifs, MANE matching, strand QC | `sample_analysis_*`, `mane_non_canonical_*`, `mane_validated_*`, `strand_audit` |
| Conservation | ±50 bp flanks of MANE-matched non-canonical junctions, BLASTN against chimp and mouse | `flank_junctions`, `conservation_blast`, `plot_conservation_*` |

Each **alignment mode** is analysed independently: `ref` (HISAT2 index built with the annotation's
splice sites and exons) and `no_ref` (genome-only index). Stages can be run separately with the
targets `download`, `indexes` and the default target (everything).

## Quick Start

The Docker image holds the software only (pinned conda environment plus TieBrush/TieCov 0.0.7);
the repository and data are bind-mounted. Run from the repository root.

```bash
docker build -t nc-splice:dev .                                     # native architecture
docker run --rm -v "$PWD:/work" nc-splice:dev bash shell/check_tools.sh

# Shortcut: repository at /work, data disk at /data (fastq_dir is /data/geuvadis/fastq)
ncs() { docker run --rm -i -v "$PWD:/work" -v /data:/data --user "$(id -u):$(id -g)" nc-splice:dev "$@"; }
```

**No-ref analysis only** (genome-only index; fits a 64 GB machine):

```bash
ncs snakemake download --configfile config/config.yaml --cores 4 --resources downloads=4
ncs snakemake indexes  --configfile config/config.yaml --config 'alignment_modes=[no_ref]' --cores 8
ncs snakemake          --configfile config/config.yaml --config 'alignment_modes=[no_ref]' \
    --cores 16 --resources mem_mb=60000 downloads=4
```

**Both alignment modes** (default): the annotation-guided HISAT2 index needs about 200 GB of RAM,
so build the indexes on a high-memory machine first.

```bash
ncs snakemake indexes --configfile config/config.yaml --cores 16 --resources mem_mb=240000
ncs snakemake --configfile config/config.yaml --cores 16 --resources mem_mb=<available MB> downloads=4
```

Notes:

- Put targets (`download`, `indexes`) **before** `--config`, and always pass `--configfile`
  together with `--config`.
- `--resources mem_mb` caps the memory Snakemake schedules per job; it does not reduce what a
  tool actually needs.
- Add `-n` for a dry run. After an interruption, rerun the same command with `--rerun-incomplete`.
- Without Docker: create the environment from `envs/nc-splice.yaml` (or the lock files), build
  TieBrush from https://github.com/alevar/tiebrush (commit `e209a95`), and run `snakemake` the
  same way.

## Configuration

| File | Purpose |
|---|---|
| [`config/config.yaml`](config/config.yaml) | Primary run: GENCODE v37 (`run_name: v37`), samples, paths, parameters |
| [`config/config.v42.yaml`](config/config.v42.yaml) | GENCODE v42 run; differs only in the annotation identity keys |
| [`config/config.synthetic.yaml`](config/config.synthetic.yaml) | Synthetic integration test |
| [`config/samples.tsv`](config/samples.tsv) | Sample manifest: ENA accession, per-mate URL, MD5 and size |

- **Samples:** 17 Geuvadis runs, ERR188023 to ERR188078 (`samples` in `config.yaml`). Override
  for a test with `--config 'samples=[60]' run_name=<name>`.
- **Alignment modes:** `alignment_modes` (default `["ref", "no_ref"]`). With
  `--config 'alignment_modes=[no_ref]'` no ref rule exists, so no ref index, alignment or output
  is built.
- **Biological parameters** (`min_junction_reads`, `flank_bp`, `blast_evalue`, conservation
  thresholds) are under `# --- Biological parameters (do NOT change silently) ---` and must not be
  changed without discussion (see [`CLAUDE.md`](CLAUDE.md)).
- **Another annotation version:** run with `--configfile config/config.v42.yaml`; outputs go to
  `results/v42/` and do not touch `results/v37/`.
- **Compute settings** (`threads_*`, `mem_mb_*`) are scheduling limits, not biological parameters.

`run_pipeline.sh` is a linear alternative to Snakemake that always runs both alignment modes;
`prepare_data.sh` is superseded by `snakemake download`.

## Testing

```bash
# Unit tests: coordinates and strand, read-support aggregation, QC table, empty inputs, downloads
docker run --rm -v "$PWD:/work" nc-splice:dev python -m unittest discover -s tests/unit -v

# Synthetic integration test: full workflow on a generated genome with known junctions,
# ground-truth checks, reruns and resume, no-ref-only run, download stage via file:// URLs
docker run --rm -v "$PWD:/work" nc-splice:dev bash tests/run_synthetic_test.sh
```

After a real run, `tests/check_real_run.py --run <run_name> --mode <ref|no_ref>` checks the output
invariants (add `--other-mode-absent` for a single-mode run).

## Outputs

Every run writes to `results/{run_name}/`, `figures/{run_name}/` and `logs/{run_name}/`.
Annotation-independent data are shared by all runs: `data/refs/`, `data/indexes/hisat2_no_ref/`,
`data/blast_db/`.

| Path under `results/{run_name}/` | Contents |
|---|---|
| `mane/` | MANE Select GTF, gene BED, splice-site table, MANE motif frequencies |
| `alignment/{mode}_sorted/` | Sorted, indexed BAMs and `bam_list.txt` (SAMs are temporary) |
| `alignment/hisat2_index_ref/` | Annotation-guided HISAT2 index (ref mode only) |
| `junctions/{mode}/{default,edge_matching}/` | TieCov junction BED, per-junction table (`filtered_splice_pair_seqs.txt`), motif frequencies |
| `junctions/{mode}/edge_matching/conserved_non_canonical.csv` | MANE-matched non-canonical junctions |
| `junctions/{mode}/strand_audit.tsv` | XS strand and MANE-matching QC |
| `conservation/em/`, `conservation/em_no_ref/` | Flank BED/FASTA and BLASTN results (ref, no-ref) |
| `qc/fastq_md5/` | One marker per verified FASTQ |

Figures are single-mode (`*_no_ref.png` for no-ref, no suffix for ref) plus
`GENCODE_{RUN_NAME}.png`. Logs and per-job benchmarks (runtime, peak memory) are in
`logs/{run_name}/` and `logs/{run_name}/benchmarks/`. Column definitions:
[`docs/methodology.md`](docs/methodology.md#output-fields).

## AWS Execution

The no-ref analysis can be run on a single EC2 instance: the repository and data live on an EBS
volume, and inputs, outputs and the Docker image are archived in S3. The step-by-step guide, from
one-time account setup to cleanup, is [`docs/aws_no_ref_runbook.md`](docs/aws_no_ref_runbook.md).
