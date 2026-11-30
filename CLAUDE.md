# CLAUDE.md

Working guide for Claude Code sessions in this repository.

## Project overview

nc-splice finds non-canonical splice junctions (donor-acceptor pair other than GT-AG, GC-AG or AT-AC)
in the human transcriptome: MANE Select introns, matched to junctions from 17 Geuvadis RNA-seq samples,
with BLASTN of the splice-site flanks against chimpanzee and mouse.

Scope: GENCODE v37 in `no_ref` mode is finished and verified on real data. `ref` mode and GENCODE v42
are implemented but not verified on real data.

| Topic | Document |
|---|---|
| Methods, conventions, output fields | `docs/methodology.md` |
| Results, limitations (S.* codes), remaining work | `docs/no_ref_results_v37.md` |
| What holds or changes in the 2025 report | `docs/report_errata_2025.md` |
| Running, archiving and restoring on AWS | `docs/aws_no_ref_runbook.md` |
| Setup and quick start | `README.md` |

## Repository structure

| Path | Contents |
|---|---|
| `workflow/Snakefile` | The workflow: `download`, `indexes`, analysis (default target) |
| `config/` | `config.yaml` (v37), `config.v42.yaml`, `config.synthetic.yaml`, `samples.tsv` (ENA manifest) |
| `scripts/` | Python analysis; `helpers.py` is shared |
| `shell/` | Shell helpers; `run_pipeline.sh` (root) is a linear alternative that always runs both modes |
| `envs/`, `Dockerfile` | Pinned environment, per-architecture locks, single image (software only) |
| `tests/` | `unit/`, `synthetic/`, `run_synthetic_test.sh`, `check_real_run.py` |
| `results_snapshot/v37_no_ref/` | Verified tables and figures with `MD5SUMS`; do not edit its data |
| `data/`, `results/`, `figures/`, `logs/` | Not tracked; outputs are namespaced by `run_name` |

## Core workflow

Run everything in the image, from the repository root (`README.md` has the full setup):

```bash
ncs() { docker run --rm -i -v "$PWD:/work" -v /data:/data --user "$(id -u):$(id -g)" nc-splice:dev "$@"; }
ncs snakemake download --configfile config/config.yaml --cores 4 --resources downloads=4
ncs snakemake indexes  --configfile config/config.yaml --config 'alignment_modes=[no_ref]' --cores 8
ncs snakemake --configfile config/config.yaml --config 'alignment_modes=[no_ref]' \
    --cores 16 --resources mem_mb=60000 downloads=4          # add -n for a dry run
```

- **Alignment modes** (`alignment_modes`): `no_ref` (genome-only index) and `ref` (annotation-guided
  index, ~200 GB RAM to build). Each is analysed on its own; downstream, the mode is only a figure label.
- **Config:** one complete, flat YAML per run. Always pass `--configfile` with `--config`. Another
  annotation changes only `run_name`, `annotation_gtf`, `annotation_url` and `annotation_md5`; no
  version-specific scripts.
- Python scripts take all paths and values as CLI arguments; shell scripts use `shell/load_config.sh`.

## Scientific invariants

Do not change any of these without explaining the rationale and getting the owner's approval.

**Junctions, support and strand** (details: `docs/methodology.md` §5; pinned by `tests/unit/` and
`tests/synthetic/`):

1. Identity is `(chrom, intron_start0, intron_end)` in the TieCov junction-BED convention: 0-based first
   intron base, exclusive end. MANE intron bounds do not depend on the strand label.
2. Read support is summed over the TieCov XS records (`+`, `-`, `.`) of a junction, within one mode,
   before `min_junction_reads` is applied.
3. MANE matching uses coordinates only. The MANE strand (GTF column 7) defines the motif; XS agreement
   is QC. Coordinates annotated on both strands are excluded from the non-canonical set.
4. Motif orientation: MANE strand at MANE introns, else XS consensus, else `unknown` (excluded from
   motif frequencies). No other strand source.

**Parameters:**

| Parameter | Value | Location |
|---|---|---|
| Minimum read support | 100 | `config/*.yaml` `min_junction_reads` |
| Flank size | 50 bp | `flank_bp` |
| BLASTN E-value | 1e-5 | `blast_evalue` |
| Reference lines in plots | 1e-40, 1e-10 | `strong_` / `moderate_conservation_threshold` |
| BLASTN task and targets | default (megablast), `-max_target_seqs 1` | `workflow/Snakefile`, `shell/conservation.sh` |
| Canonical pairs | GT-AG, GC-AG, AT-AC | `CANONICAL_PAIRS` in `scripts/` |
| TieBrush styles | default and `-E` (edge-matching) | `workflow/Snakefile`, `shell/extract_junctions.sh` |
| Samples | 17 ERR1880xx runs | `samples` in config, `config/samples.tsv` |

Keep the comment `# --- Biological parameters (do NOT change silently ...) ---` in the configs.

**Wording:** junctions are "MANE-matched with RNA-seq read support", not "validated". A missing mouse hit
does not show lack of conservation; chimpanzee similarity does not show function.

## Testing

```bash
D() { docker run --rm -v "$PWD:/work" nc-splice:dev "$@"; }
D bash shell/check_tools.sh                                # pinned tool versions
D python -m unittest discover -s tests/unit                # unit tests
D bash tests/run_synthetic_test.sh                         # full workflow on a synthetic genome
(cd results_snapshot/v37_no_ref && md5sum -c MD5SUMS)      # tracked results
D python3 tests/check_real_run.py --run v37 --mode no_ref --other-mode-absent   # needs local results/
```

On macOS run the tests in the container (the host lacks `md5sum` and GNU tools). For any edit: `bash -n` or
`python -m py_compile`; for workflow edits also a dry run and the synthetic test.

## Development rules

- **Minimal changes.** Read a file before editing it; do not refactor, restyle or add dependencies,
  containers or orchestration beyond the task. Do not change plot aesthetics or `helpers.py` unless asked.
- **Style.** Python: `argparse`, `logging`, no `plt.show()`, no external tools via `subprocess`. Shell:
  `set -euo pipefail`, quoted variables, no hard-coded paths. Tests: stdlib `unittest`.
- **Reproducibility.** Never overwrite verified results; never claim something works before testing it.
- **Git.** Work on `dev` in small commits (`<type>: <description>`). Do not use `git add .` unchecked.
  Push, PR, merge, tag, history rewrite, force-push and object pruning need explicit approval.
- **Never commit** credentials, keys, BAM/FASTQ/FASTA references, indexes or other large data.
- **AWS.** No instance, storage, IAM or key-pair action without explicit approval; state the expected cost.
- **Stop and report** if a task needs a scientific change, a new dependency or an irreversible action.
