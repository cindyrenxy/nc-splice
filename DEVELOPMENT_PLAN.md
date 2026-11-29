# DEVELOPMENT_PLAN.md
## nc-splice: Non-Canonical Splice Junction Discovery Pipeline

**Branch:** all implementation work committed incrementally to `dev`; merge to `main` only when a phase is validated end-to-end.

---

## 1. Current-State Audit

### 1.1 Current Directory Structure

```
nc-splice/                        # flat — everything at root level
├── alignment.sh                  # HISAT2 alignment with reference annotation
├── alignment_no_ref.sh           # HISAT2 alignment without reference (also builds index)
├── sort.sh                       # SAM → sorted BAM (samtools + GNU parallel)
├── filter.sh                     # partial/redundant tiecov extraction (mostly commented out)
├── extract_junctions.sh          # tiebrush merge + samtools filter + tiecov (all 4 modes)
├── extract_mane_exons.sh         # awk: extract MANE Select exons from GENCODE GTF
├── extract_mane_genes.sh         # grep+awk: extract MANE gene BED coordinates
├── conserved_junction_analysis.sh# makeblastdb + bedtools getfasta + blastn (chimp + mouse)
├── helpers.py                    # shared functions (imported by mane_analysis, sample_analysis)
├── mane_analysis.py              # MANE annotation splice pair classification (Fig 1)
├── mane_non_canonical_type_distribution.py  # boxplot of non-canonical pair types
├── mane_validated_junction.py    # match MANE coords to Geuvadis junctions (Fig 4)
├── sample_analysis.py            # Geuvadis RNA-seq junction analysis + heatmaps (Fig 2, 3)
├── flank_conserved_junction.py   # 100 bp flanking BED for BLASTN input
├── plot_conservation.py          # BLASTN e-value bar plots (Fig 5)
├── README.md
└── .gitignore                    # ignores data/, figures/, tiebrush, tiecov binaries
```

No subdirectories; no config file; no environment specification; no master runner.

---

### 1.2 Current Workflow (raw inputs → final outputs)

| Step | Script(s) | Inputs | Outputs |
|------|-----------|--------|---------|
| 1 | `extract_mane_exons.sh` | `data/gencode_v37/gencode.v37.annotation.gtf`, `data/gencode_v42/gencode.human.v42.annotation.gtf` | `data/gencode_v37/mane.v37.gtf`, `data/gencode_v42/mane.v42.gtf` |
| 2 | `extract_mane_genes.sh` | `data/gencode_v37/gencode.v37.annotation.gtf` | `data/gencode_v37/mane.gene_ids.txt`, `data/gencode_v37/mane.v37.genes.bed` |
| 3 | `mane_analysis.py` | `mane.v37.gtf`, `mane.v42.gtf`, `GRCh38.p13.genome.fa` | `splice_coords.mane.v37.bed`, `splice_sites.mane.v37.csv`, `splice_pair_analysis.csv`, `figures/GENCODE_V37.png`, `figures/GENCODE_V42.png` |
| 4a | `alignment.sh` | FASTQ from 17 Geuvadis samples, pre-built HISAT2 index | `data/hisat_alignment/ERR1880*.sam` |
| 4b | `alignment_no_ref.sh` | FASTQ, `GRCh38.p13.genome.fa` (builds index first) | `data/hisat2_index_no_ref/`, `data/hisat_alignment_no_ref/ERR1880*.sam` |
| 5 | `sort.sh` | `data/hisat_alignment_no_ref/*.sam` (ref-guided path commented out) | `data/sorted_bam_no_ref/*.sorted.bam`, `sorted_bam_list_no_ref.txt` |
| 6 | `extract_junctions.sh` | `data/bam_list.txt`, `data/sorted_bam_list_no_ref.txt`, `mane.v37.genes.bed` | merged BAMs, filtered BAMs, junction BED files for all 4 modes |
| 7 | `sample_analysis.py` | junction BED files, `GRCh38.p13.genome.fa` | `filtered_splice_pair_seqs.txt`, `filtered_splice_pair_analysis.csv`, heatmap/bar figures |
| 8 | `mane_non_canonical_type_distribution.py` | `splice_pair_analysis.csv`, `filtered_splice_pair_seqs.txt` | `figures/non_canonical_distribution*.png` |
| 9 | `mane_validated_junction.py` | `filtered_splice_pair_seqs.txt`, `splice_sites.mane.v37.csv` | `data/edge_matching/conserved_non_canonical.csv`, `data/no_ref/edge_matching/conserved_non_canonical.csv`, violin plot figures |
| 10 | `flank_conserved_junction.py` | `conserved_non_canonical.csv` | `conserved_jucntions.bed` (**typo**) |
| 11 | `conserved_junction_analysis.sh` | `conserved_junctions.fa` (from bedtools getfasta on the BED above), chimp/mouse reference FAs | `data/blastn/em/chimp_blast_results.tsv`, `mouse_blast_results.tsv`, detail alignments |
| 12 | `plot_conservation.py` | blastn TSV results | `figures/chimp_eval*.png`, `figures/mouse_eval*.png` |

**Four analysis modes** (alignment × junction extraction):
- default-mode + reference annotation
- edge-matching-mode + reference annotation
- default-mode + no reference
- edge-matching-mode + no reference

The paper focuses on edge-matching results, but all four modes are processed.

---

### 1.3 Script Dependencies

```
extract_mane_exons.sh ─────────────────────────────┐
extract_mane_genes.sh ─────────────────────────────┤
                                                    ▼
                                            mane_analysis.py ──────────────────────┐
                                              (uses helpers.py)                    │
                                                                                   │
alignment.sh ──────┐                                                               │
alignment_no_ref.sh┤                                                               │
                   ▼                                                               │
                sort.sh ──────────────────────────────────────────────────────────┤
                   │                                                               │
                   ▼                                                               │
           extract_junctions.sh                                                    │
                   │                                                               │
                   ▼                                                               ▼
           sample_analysis.py ──────────────► mane_validated_junction.py ◄────────┘
           (uses helpers.py)                          │
                   │                                  │
                   ▼                                  ▼
   mane_non_canonical_type_distribution.py    flank_conserved_junction.py
                                                      │
                                                      ▼
                                        conserved_junction_analysis.sh
                                                      │
                                                      ▼
                                             plot_conservation.py
```

`helpers.py` is shared between `mane_analysis.py` and `sample_analysis.py`.

---

### 1.4 Hard-Coded Paths

| Script | Hard-Coded Value | Problem |
|--------|-----------------|---------|
| `alignment.sh` | `/opt/ccb/data/Geuvadis/hg38c_hisat/hg38c_gencode.v37` | HPC-only HISAT2 index |
| `alignment.sh` | `/opt/ccb/data/Geuvadis/data` | HPC-only FASTQ location |
| `alignment_no_ref.sh` | `/opt/ccb/data/Geuvadis/data` | HPC-only FASTQ location |
| `extract_junctions.sh` | `./tiebrush`, `./tiecov` | Binaries assumed in CWD |
| `filter.sh` | `./tiecov` | Binary assumed in CWD |
| `conserved_junction_analysis.sh` | `data/ref_genome/mPanTro3-v2.0.fa` | Local path to chimp genome |
| `conserved_junction_analysis.sh` | `data/ref_genome/GRCm39.genome.fa` | Local path to mouse genome |
| `sample_analysis.py` | `"data/gencode_v37/GRCh38.p13.genome.fa"` (inside function body) | Not parameterized |
| All Python scripts | `data/gencode_v37/`, `data/gencode_v42/`, `data/edge_matching/`, etc. | Duplicated, non-configurable |
| All Python scripts | `figures/` | Directory never created by any script |

---

### 1.5 HPC-Specific Assumptions

- `/opt/ccb/data/` prefix — specific to Johns Hopkins CCB HPC cluster
- GNU `parallel` for multi-sample alignment and SAM sorting — may not exist on EC2 (needs install)
- `tiebrush` and `tiecov` binaries placed directly in the project CWD (gitignored); no install path documented
- Implicitly assumes all tools (`hisat2`, `samtools`, `blastn`, `bedtools`, `makeblastdb`) are on `$PATH` with no version pins

---

### 1.6 Environment Assumptions

No `environment.yml`, `requirements.txt`, or conda spec file exists. From README and imports:

**Python packages:** `numpy`, `pandas`, `biopython`, `matplotlib`, `seaborn`  
**External tools (no version pinned):** `hisat2`, `samtools`, `tiebrush`, `tiecov`, `blastn`/`makeblastdb`, `bedtools`, `parallel`

---

### 1.7 Duplicated or Obsolete Scripts

| Script | Status | Reason |
|--------|--------|--------|
| `filter.sh` | **Largely obsolete** | All active commands also exist in `extract_junctions.sh`; reference-mode commands are commented out; the two uncommented `samtools view` lines are a subset of `extract_junctions.sh` |
| `sort.sh` | **Partial** | The reference-guided alignment sort path is commented out; only no-ref mode is active |
| `alignment.sh` vs `alignment_no_ref.sh` | Near-duplicate logic | Differ only in index path and output directory; could be unified into one parameterized script |

---

### 1.8 Unclear Input/Output Conventions

- `extract_junctions.sh` requires `data/bam_list.txt` (list of sorted BAM paths for reference-guided alignment) — **this file is not generated by any script in the repository**. It must have been created manually on HPC.
- `sorted_bam_list_no_ref.txt` is written by `sort.sh` but to the wrong relative path (project root rather than `data/`), while `extract_junctions.sh` reads it from `data/`.
- `figures/` directory must exist before any Python script runs, but no script creates it.
- `sample_analysis.py` has a bug: when `read_analysis_result()` computes `default_result`, it calls `data_processing(os.path.join(em_dir, ...))` instead of `data_processing(os.path.join(default_dir, ...))` — both default and edge-matching results are read from `em_dir`.
- `flank_conserved_junction.py` writes to `conserved_jucntions.bed` (typo: "jucntions"), but `conserved_junction_analysis.sh` reads from `conserved_jucntions.bed` — the typo is **consistent** between the two files, so the pipeline happens to work. However, `bedtools getfasta` writes to `conserved_junctions.fa` (correct spelling), making the fa filename inconsistent with the bed filename. This should be fixed during refactor.

---

### 1.9 Fragile Points That May Prevent Portability

1. `/opt/ccb/` paths will fail immediately on any system that is not the CCB HPC
2. `tiebrush`/`tiecov` binaries must be compiled from source; no install instructions provided
3. `data/bam_list.txt` missing from repo — pipeline cannot run `extract_junctions.sh` without it
4. `figures/` directory never created — all matplotlib `.savefig()` calls will fail with `FileNotFoundError`
5. GNU `parallel` may not be installed on a fresh EC2 instance
6. No `set -euo pipefail` in any shell script — errors are silently ignored
7. `plot_conservation.py` calls `plt.show()` — blocks in a headless EC2 environment
8. `mane_analysis.py`, `mane_validated_junction.py`, and `sample_analysis.py` also call `plt.show()`
9. Python scripts run from whichever directory they are invoked from — all relative paths will break if not run from project root

---

## 2. Target Repository Architecture

```
nc-splice/
├── config/
│   └── config.yaml               # all paths, parameters, sample list
├── workflow/
│   └── Snakefile                 # complete DAG for phases 1–4
├── scripts/
│   ├── helpers.py                # shared Python utilities (unchanged logic)
│   ├── mane_analysis.py          # refactored: CLI args, no plt.show()
│   ├── mane_non_canonical_type_distribution.py
│   ├── mane_validated_junction.py
│   ├── sample_analysis.py
│   ├── flank_conserved_junction.py
│   └── plot_conservation.py
├── shell/
│   ├── alignment.sh              # refactored: reads paths from env/args
│   ├── sort.sh
│   └── extract_junctions.sh
├── envs/
│   └── nc-splice.yaml            # conda environment spec (pinned versions)
├── data/
│   └── test/                     # small test dataset (chr22 subset or single sample)
├── results/                      # all pipeline outputs (gitignored except structure)
│   ├── mane/
│   ├── alignment/
│   ├── junctions/
│   └── conservation/
├── logs/                         # one log file per rule/script run
├── figures/                      # plots (gitignored)
├── run_pipeline.sh               # master runner (no Snakemake required)
├── README.md
├── DEVELOPMENT_PLAN.md           # this file — updated as work progresses
└── CLAUDE.md                     # instructions for Claude Code
```

Rationale for deviations from the suggested template:
- `shell/` subdirectory added to separate shell from Python scripts
- `run_pipeline.py` changed to `run_pipeline.sh` — the pipeline is orchestrated by shell tools (`hisat2`, `samtools`, `tiebrush`); a shell master runner is simpler and more idiomatic
- No `src/` layer — this is analysis code, not a library

---

## 3. Phase 1 — Refactor Existing Pipeline

**Goal:** Identical scientific outputs; no hard-coded machine paths; runnable on any Linux machine with tools installed.

### 3.1 Files to Move, Rename, or Add

| Action | Source | Destination | Notes |
|--------|--------|-------------|-------|
| Move | `helpers.py` | `scripts/helpers.py` | No logic change |
| Move | `mane_analysis.py` | `scripts/mane_analysis.py` | Add argparse |
| Move | `mane_non_canonical_type_distribution.py` | `scripts/mane_non_canonical_type_distribution.py` | Add argparse |
| Move | `mane_validated_junction.py` | `scripts/mane_validated_junction.py` | Add argparse |
| Move | `sample_analysis.py` | `scripts/sample_analysis.py` | Fix default_result bug; add argparse |
| Move | `flank_conserved_junction.py` | `scripts/flank_conserved_junction.py` | Fix typo; add argparse |
| Move | `plot_conservation.py` | `scripts/plot_conservation.py` | Remove plt.show(); add argparse |
| Move | `alignment.sh` + `alignment_no_ref.sh` | `shell/alignment.sh` | Merge into one parameterized script |
| Move | `sort.sh` | `shell/sort.sh` | Enable both ref and no-ref modes |
| Move | `extract_junctions.sh` | `shell/extract_junctions.sh` | Parameterize paths |
| Retire | `filter.sh` | — | Redundant with extract_junctions.sh |
| Move | `extract_mane_exons.sh` + `extract_mane_genes.sh` | `shell/prepare_mane.sh` | Merge into one setup script |
| Move | `conserved_junction_analysis.sh` | `shell/conservation.sh` | Parameterize paths |
| Add | — | `config/config.yaml` | All paths and parameters |
| Add | — | `envs/nc-splice.yaml` | Conda spec |
| Add | — | `run_pipeline.sh` | Master runner |
| Add | — | `data/test/` | Test data subset |

### 3.2 Strategy for Removing Hard-Coded Paths

All machine-specific paths move to `config/config.yaml`. Shell scripts source a `load_config.sh` helper that exports YAML values as environment variables (using a small `yq` or `python -c` one-liner). Python scripts accept all paths as CLI arguments via `argparse`.

Example `config.yaml` keys:
```yaml
samples: [23, 25, 28, 30, 31, 33, 34, 35, 36, 37, 40, 42, 44, 57, 60, 66, 78]
sample_prefix: "ERR1880"
fastq_dir: "/data/geuvadis/fastq"            # user sets this
hisat2_index_ref: "/data/hisat2/hg38c_gencode.v37"  # user sets this
genome_fasta: "data/gencode_v37/GRCh38.p13.genome.fa"
gencode_v37_gtf: "data/gencode_v37/gencode.v37.annotation.gtf"
gencode_v42_gtf: "data/gencode_v42/gencode.human.v42.annotation.gtf"
chimp_fasta: "data/ref_genome/mPanTro3-v2.0.fa"
mouse_fasta: "data/ref_genome/GRCm39.genome.fa"
tiebrush_bin: "tiebrush"   # assumes on PATH after install; override if needed
tiecov_bin: "tiecov"
parallel_jobs: 4
min_junction_reads: 100    # biological threshold — do NOT change silently
flank_bp: 50               # conservation flanking window — do NOT change silently
blast_evalue: 1e-5
results_dir: "results"
figures_dir: "figures"
logs_dir: "logs"
```

### 3.3 Proposed CLI Interfaces for Python Scripts

Each script accepts explicit path arguments; no file path is inferred from a global.

```bash
python scripts/mane_analysis.py \
  --v37-gtf data/gencode_v37/mane.v37.gtf \
  --v42-gtf data/gencode_v42/mane.v42.gtf \
  --genome data/gencode_v37/GRCh38.p13.genome.fa \
  --outdir results/mane \
  --figures figures

python scripts/sample_analysis.py \
  --junction-bed results/junctions/edge_matching/filtered.out.junctions.bed \
  --genome data/gencode_v37/GRCh38.p13.genome.fa \
  --mode edge_matching \
  --outdir results/junctions/edge_matching \
  --figures figures

python scripts/mane_validated_junction.py \
  --em-dir results/junctions/edge_matching \
  --mane-file results/mane/splice_sites.mane.v37.csv \
  --outdir results/junctions/edge_matching \
  --figures figures

python scripts/flank_conserved_junction.py \
  --input results/junctions/edge_matching/conserved_non_canonical.csv \
  --output results/conservation/em/conserved_junctions.bed \
  --flank 50

python scripts/plot_conservation.py \
  --chimp-tsv results/conservation/em/chimp_blast_results.tsv \
  --mouse-tsv results/conservation/em/mouse_blast_results.tsv \
  --outdir figures \
  --suffix em
```

Shell scripts accept positional arguments or source config:
```bash
bash shell/alignment.sh --mode ref     # uses config.yaml for paths
bash shell/alignment.sh --mode no_ref
```

### 3.4 Master Runner Design (`run_pipeline.sh`)

```bash
#!/usr/bin/env bash
set -euo pipefail

CONFIG="config/config.yaml"
MODE="${1:-all}"   # all | mane | alignment | junctions | validation | conservation

source shell/load_config.sh "$CONFIG"
mkdir -p "$RESULTS_DIR" "$FIGURES_DIR" "$LOGS_DIR"

case "$MODE" in
  all|mane)         bash shell/prepare_mane.sh        2>&1 | tee logs/prepare_mane.log
                    python scripts/mane_analysis.py ...  2>&1 | tee logs/mane_analysis.log
                    ;;&  # fallthrough
  all|alignment)    bash shell/alignment.sh --mode ref    2>&1 | tee logs/alignment_ref.log
                    bash shell/alignment.sh --mode no_ref 2>&1 | tee logs/alignment_no_ref.log
                    bash shell/sort.sh                    2>&1 | tee logs/sort.log
                    ;;&
  all|junctions)    bash shell/extract_junctions.sh 2>&1 | tee logs/extract_junctions.log
                    python scripts/sample_analysis.py ... 2>&1 | tee logs/sample_analysis.log
                    ;;&
  all|validation)   python scripts/mane_non_canonical_type_distribution.py ...
                    python scripts/mane_validated_junction.py ...
                    python scripts/flank_conserved_junction.py ...
                    ;;&
  all|conservation) bash shell/conservation.sh         2>&1 | tee logs/conservation.log
                    python scripts/plot_conservation.py ... 2>&1 | tee logs/plot_conservation.log
                    ;;
esac
echo "Pipeline complete."
```

The runner does not replace Snakemake — it is a simpler alternative for users who want linear execution without a workflow manager.

### 3.5 Configuration Strategy

Single `config/config.yaml` is the single source of truth. Shell scripts source it using a tiny helper (`load_config.sh`). Python scripts receive all paths as CLI arguments (the master runner reads from config and passes them in). This means the Python scripts themselves have no dependency on the YAML format — they remain testable independently.

### 3.6 Standardized Output Layout

```
results/
├── mane/
│   ├── splice_coords.mane.v37.bed
│   ├── splice_sites.mane.v37.csv
│   ├── splice_coords.mane.v42.bed
│   ├── splice_sites.mane.v42.csv
│   ├── splice_pair_analysis.v37.csv
│   └── splice_pair_analysis.v42.csv
├── alignment/
│   ├── ref/ERR1880*.sam
│   ├── ref_sorted/ERR1880*.sorted.bam
│   ├── no_ref/ERR1880*.sam
│   └── no_ref_sorted/ERR1880*.sorted.bam
├── junctions/
│   ├── ref/default/
│   ├── ref/edge_matching/
│   ├── no_ref/default/
│   └── no_ref/edge_matching/
│       ├── merged.bam
│       ├── filtered_merged.bam
│       ├── filtered.out.junctions.bed
│       ├── filtered_splice_pair_seqs.txt
│       ├── filtered_splice_pair_analysis.csv
│       └── conserved_non_canonical.csv
└── conservation/
    ├── em/
    │   ├── conserved_junctions.bed
    │   ├── conserved_junctions.fa
    │   ├── chimp_blast_results.tsv
    │   └── mouse_blast_results.tsv
    └── em_no_ref/
```

### 3.7 Logging and Error-Handling Strategy

- All shell scripts begin with `set -euo pipefail`
- Each major step logs to `logs/<step_name>.log` via tee
- Python scripts use the `logging` module at INFO level; errors raised as exceptions (not `sys.exit(1)` with a message)
- Master runner catches non-zero exit codes and prints which step failed
- `mkdir -p` for all output directories at the start of each script/rule

### 3.8 Validation Criteria for Phase 1

- Run `mane_analysis.py` on the original inputs and diff the CSV output against a saved reference output (md5 or row count at minimum)
- Confirm `figures/GENCODE_V37.png` and `GENCODE_V42.png` are produced without error
- Confirm all four junction BED files are produced with non-zero line counts
- Confirm `conserved_non_canonical.csv` row counts match original
- Confirm BLASTN TSV files are non-empty
- No `plt.show()` calls block execution

---

## 4. Phase 2 — Snakemake Workflow

### 4.1 Proposed DAG

```
prepare_mane ──────────────────────────────────────────────────┐
     │                                                          │
     ▼                                                          ▼
mane_analysis                                         [used by validate_junctions]
     │
     └──────────────────────────────────────────────────────┐
                                                            │
align_ref (per sample) ──► sort_ref (per sample) ─┐        │
                                                   ▼        │
align_no_ref (per sample) ► sort_no_ref (per sample)─► extract_junctions (×4 modes)
                                                              │
                                                              ▼
                                                       sample_analysis (×4 modes)
                                                              │
                                                              ▼
                                                   mane_non_canonical_distribution
                                                   validate_junctions ◄─────────────┘
                                                              │
                                                              ▼
                                                     flank_junctions
                                                              │
                                                              ▼
                                                   conservation_blast
                                                              │
                                                              ▼
                                                    plot_conservation
                                                              │
                                                              ▼
                                                            [all]
```

### 4.2 Mapping from Existing Scripts to Snakemake Rules

| Rule | Replaces | Key `input` / `output` |
|------|----------|------------------------|
| `prepare_mane` | `extract_mane_exons.sh`, `extract_mane_genes.sh` | GTF → `mane.v37.gtf`, `mane.v37.genes.bed` |
| `mane_analysis` | `mane_analysis.py` | `mane.v37.gtf`, genome FA → `splice_pair_analysis.v37.csv`, figures |
| `align` (per sample, per mode) | `alignment.sh`, `alignment_no_ref.sh` | FASTQ pair → SAM |
| `sort_bam` (per sample, per mode) | `sort.sh` | SAM → sorted BAM |
| `merge_and_filter_junctions` (per mode) | `extract_junctions.sh` | BAM list, `mane.v37.genes.bed` → junction BED |
| `sample_analysis` (per mode) | `sample_analysis.py` | junction BED, genome FA → `filtered_splice_pair_seqs.txt`, figures |
| `mane_non_canonical_distribution` | `mane_non_canonical_type_distribution.py` | `splice_pair_analysis.csv`, `filtered_splice_pair_seqs.txt` → figures |
| `validate_junctions` (per mode) | `mane_validated_junction.py` | `filtered_splice_pair_seqs.txt`, `splice_sites.mane.v37.csv` → `conserved_non_canonical.csv` |
| `flank_junctions` (per mode) | `flank_conserved_junction.py` | `conserved_non_canonical.csv` → `conserved_junctions.bed` |
| `conservation_blast` (per mode) | `conserved_junction_analysis.sh` | `conserved_junctions.bed`, chimp/mouse FA → BLASTN TSVs |
| `plot_conservation` (per mode) | `plot_conservation.py` | BLASTN TSVs → figures |
| `all` | — | All final figures and CSVs |

### 4.3 Expected Inputs and Outputs Per Rule

```python
rule align:
    input:
        r1 = lambda wc: config["fastq_dir"] + f"/{wc.sample}_1.fastq.gz",
        r2 = lambda wc: config["fastq_dir"] + f"/{wc.sample}_2.fastq.gz",
        index = lambda wc: config["hisat2_index_ref"] if wc.mode == "ref" else "results/alignment/no_ref_index/hg38"
    output:
        sam = "results/alignment/{mode}/{sample}.sam"
    log: "logs/align_{mode}_{sample}.log"

rule sort_bam:
    input: "results/alignment/{mode}/{sample}.sam"
    output: "results/alignment/{mode}_sorted/{sample}.sorted.bam"
    log: "logs/sort_{mode}_{sample}.log"

rule merge_and_filter_junctions:
    input:
        bams = expand("results/alignment/{mode}_sorted/{sample}.sorted.bam",
                      sample=config["samples"], allow_missing=True),
        bed  = "data/gencode_v37/mane.v37.genes.bed"
    output:
        junctions = "results/junctions/{mode}/{style}/filtered.out.junctions.bed"
    # mode = ref|no_ref; style = default|edge_matching
```

### 4.4 Environment Handling

Single conda environment file `envs/nc-splice.yaml` covers all Python dependencies. External binaries (`hisat2`, `samtools`, `tiebrush`, `tiecov`, `blastn`, `bedtools`, `parallel`) are documented with version requirements in the environment file where conda-installable, and in `README.md` for those that must be compiled from source (`tiebrush`, `tiecov`).

The Snakefile uses `conda: "../envs/nc-splice.yaml"` for Python rules. Shell tool availability is checked at startup with a `validate_tools` rule.

### 4.5 Configuration Handling

`configfile: "config/config.yaml"` at the top of the Snakefile. All parameters accessed as `config["key"]`. No hard-coded values inside rules.

### 4.6 Parallelization Strategy

- `align` and `sort_bam` rules run per-sample — Snakemake fans them out automatically with `--cores N`
- `merge_and_filter_junctions` runs once per mode after all samples are sorted
- `sample_analysis`, `validate_junctions`, `flank_junctions`, `conservation_blast`, `plot_conservation` run per mode (4 modes) — also parallelizable
- A single EC2 instance with 8–16 cores can process all 17 samples in 2–3 waves

### 4.7 Final Target Rule

```python
rule all:
    input:
        expand("figures/chimp_eval{suffix}.png", suffix=["", "_no_ref"]),
        expand("figures/mouse_eval{suffix}.png", suffix=["", "_no_ref"]),
        "figures/GENCODE_V37.png",
        "figures/GENCODE_V42.png",
        expand("results/junctions/{mode}/edge_matching/conserved_non_canonical.csv",
               mode=["ref", "no_ref"])
```

### 4.8 Validation Criteria for Phase 2

- `snakemake --dry-run` produces a non-empty DAG with no missing input errors
- End-to-end run completes on the test dataset without errors
- All output files from Phase 1 validation are reproduced with matching checksums
- `snakemake --rerun-incomplete` correctly resumes after a simulated interruption

---

## 5. Phase 3 — AWS EC2 Validation

### 5.1 Minimum AWS Architecture

Single EC2 Linux instance. No distributed infrastructure. No ECS, Batch, Lambda, or RDS.

### 5.2 Recommended EC2 Instance

| Task | Recommendation |
|------|---------------|
| Full pipeline (17 samples) | `r6i.4xlarge` (16 vCPU, 128 GB RAM) — HISAT2 and samtools benefit from RAM; tiebrush merge is memory-intensive |
| Test run (1–2 samples, chr22 subset) | `r6i.xlarge` (4 vCPU, 32 GB RAM) — sufficient for validation |
| OS | Ubuntu 22.04 LTS (free tier compatible AMI; familiar package manager) |

### 5.3 Storage Strategy (EBS)

- Root volume: 30 GB gp3 (OS + conda + tools)
- Data volume: 500–1000 GB gp3 for full run (reference genomes ~10 GB, FASTQ ~250 GB for 17 samples, intermediate BAMs ~200 GB)
- Test run: 50 GB data volume is sufficient for a chr22 subset of 1–2 samples
- Mount data volume at `/data`; point `config.yaml` `fastq_dir` and reference paths there
- No S3 required for a single-instance run. S3 is useful only for archiving results after the run; document an optional `aws s3 sync results/ s3://your-bucket/nc-splice/` step.

### 5.4 Environment Installation

```bash
# Install conda
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh -b -p $HOME/miniconda3
source $HOME/miniconda3/etc/profile.d/conda.sh

# Create environment from spec
conda env create -f envs/nc-splice.yaml
conda activate nc-splice

# Install GNU parallel (not in conda)
sudo apt-get install -y parallel

# Build tiebrush and tiecov from source (no conda package)
git clone https://github.com/alevar/tiebrush.git && cd tiebrush
make
sudo cp tiebrush tiecov /usr/local/bin/
```

HISAT2, samtools, BLAST+, and bedtools are all available via conda-forge/bioconda and should be pinned in `envs/nc-splice.yaml`.

### 5.5 Repository Setup

```bash
git clone https://github.com/cindyrenxy/transcriptome_proj.git nc-splice
cd nc-splice
git checkout dev
```

Edit `config/config.yaml` to point `fastq_dir`, genome paths, and index paths to the mounted EBS data volume.

### 5.6 Test-Data Transfer

For validation, use a chr22 subset of one or two Geuvadis samples:
```bash
# On EC2: download one sample from ENA
wget ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR188/ERR188023/ERR188023_1.fastq.gz -P /data/fastq/
wget ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR188/ERR188023/ERR188023_2.fastq.gz -P /data/fastq/

# Subset to chr22 reads only (after a quick alignment) or use seqtk to take 1M reads
seqtk sample -s42 /data/fastq/ERR188023_1.fastq.gz 1000000 > data/test/ERR188023_1.fastq.gz
seqtk sample -s42 /data/fastq/ERR188023_2.fastq.gz 1000000 > data/test/ERR188023_2.fastq.gz
```

Reference genomes and annotations can be downloaded directly on EC2 using `wget` from NCBI/Ensembl/GENCODE URLs — document all URLs in README.

### 5.7 Execution Steps

```bash
# Linear runner (no Snakemake)
bash run_pipeline.sh all 2>&1 | tee logs/full_run.log

# Or via Snakemake
snakemake --cores 4 --use-conda --configfile config/config.yaml
```

### 5.8 Result Retrieval

```bash
# From local machine
scp -r ubuntu@<ec2-ip>:~/nc-splice/figures/ ./local_figures/
scp -r ubuntu@<ec2-ip>:~/nc-splice/results/ ./local_results/

# Or sync to S3 for archival
aws s3 sync results/ s3://your-bucket/nc-splice/results/
aws s3 sync figures/ s3://your-bucket/nc-splice/figures/
```

### 5.9 Cleanup / Termination

```bash
# Archive results before termination
aws s3 sync results/ s3://your-bucket/nc-splice/results/ --storage-class STANDARD_IA

# Terminate instance (from AWS console or CLI)
aws ec2 terminate-instances --instance-ids i-xxxxxxxxxxxx

# Delete EBS volumes after confirming data is safe
aws ec2 delete-volume --volume-id vol-xxxxxxxxxxxx
```

### 5.10 Approximate Cost (test run, `r6i.xlarge`)

| Resource | Est. Cost |
|----------|-----------|
| EC2 `r6i.xlarge` (~4–8 hours) | ~$1.50–$3.00 |
| EBS 50 GB gp3 (1 day) | ~$0.20 |
| Data transfer out (<1 GB results) | ~$0.09 |
| **Total** | **~$2–4** |

Full run (17 samples, `r6i.4xlarge`, ~24 hours): ~$40–60. Spot instances can reduce cost by ~70%.

---

## 6. Implementation Order

All changes committed incrementally to the `dev` branch. Merge to `main` only at phase completion after validation.

### Phase 1 Tasks (Refactor)

| Task | Commit message prefix | Depends on |
|------|----------------------|------------|
| [x] 1.1 Create `config/config.yaml` with all paths and parameters | 7ef7c7d | — |
| [x] 1.2 Create `envs/nc-splice.yaml` conda spec | 7ef7c7d | — |
| [x] 1.3 Create `scripts/` and `shell/` directories; move files | 915fb7a, 3f08b96 | 1.1 |
| [x] 1.4 Fix `flank_conserved_junction.py` typo (`jucntions`) | 915fb7a | 1.3 |
| [x] 1.5 Fix `sample_analysis.py` bug (default_result reads from wrong dir) | 915fb7a | 1.3 |
| [x] 1.6 Add `argparse` to all Python scripts | 915fb7a | 1.3 |
| [x] 1.7 Remove all `plt.show()` calls | 915fb7a | 1.6 |
| [x] 1.8 Add `set -euo pipefail` and config sourcing to all shell scripts | 3f08b96 | 1.1, 1.3 |
| [x] 1.9 Merge `alignment.sh` + `alignment_no_ref.sh` into `shell/alignment.sh` | 3f08b96 | 1.8 |
| [x] 1.10 Create `shell/prepare_mane.sh` from two MANE extraction scripts | 3f08b96 | 1.8 |
| [x] 1.11 Retire `filter.sh` (redundant) | 50cdc8a | 1.10 |
| [x] 1.12 Add `mkdir -p` for figures/ and results/ to master runner and scripts | 64e69df | 1.6 |
| [x] 1.13 Write `run_pipeline.sh` master runner + `prepare_data.sh` (Tier 1) | 64e69df | 1.1, 1.6, 1.8 |
| [x] 1.14 Test dataset: replaced by deterministic synthetic dataset (`tests/synthetic/`) instead of a chr22 subset | 2e1ec25 | — |
| [x] 1.15 Validate Phase 1 end-to-end on test data | a1e5840 — `run_pipeline.sh` on synthetic data, byte-identical to Snakemake | All above |

**Can be skipped without weakening the project:**
- Merging `alignment.sh` + `alignment_no_ref.sh` (tasks 1.9) — two clean parameterized scripts is acceptable
- Merging `extract_mane_exons.sh` + `extract_mane_genes.sh` (task 1.10) — also fine as two separate scripts

### Phase 2 Tasks (Snakemake)

| Task | Commit message prefix | Depends on |
|------|----------------------|------------|
| [x] 2.1 Write `workflow/Snakefile` skeleton with `configfile` and `rule all` | `snakemake: add complete Snakefile` | Phase 1 complete |
| [x] 2.2 Add `prepare_mane` and `mane_analysis` rules | (same commit as 2.1) | 2.1 |
| [x] 2.3 Add `align` rule (per sample, per mode) | (same commit as 2.1) | 2.2 |
| [x] 2.4 Add `sort_bam` and `write_bam_list` rules | (same commit as 2.1) | 2.3 |
| [x] 2.5 Add `extract_junctions` rule (all 4 mode×style combinations) | (same commit as 2.1) | 2.4 |
| [x] 2.6 Add `sample_analysis` rule | (same commit as 2.1) | 2.5 |
| [x] 2.7 Add `mane_validated` and `mane_non_canonical` rules | (same commit as 2.1) | 2.6 |
| [x] 2.8 Add `flank_junctions`, `build_blast_db`, and `conservation_blast` rules | (same commit as 2.1) | 2.7 |
| [x] 2.9 Add `plot_conservation` rule; finalize `rule all` | (same commit as 2.1) | 2.8 |
| [x] 2.10 Dry-run and fix DAG errors | f5508ee..a46044c — production dry-run 160 jobs (v37, v42) | Snakemake in Docker image |
| [x] 2.11 Validate on test data | synthetic integration test in Docker (31/31); `--use-conda` path not exercised | 2.10 |

### Phase 2b Tasks (Hardening, container, synthetic test) — added after second audit

Bugs found in the read-only audit (see audit report, 2026-11-03). One commit per fix.

| Task | Notes |
|------|-------|
| [x] H.1 Fix Snakefile `configfile` path (resolved relative to CWD, not Snakefile) | f5508ee |
| [x] H.2 Fix `sample_analysis.py` cache so Snakemake reruns regenerate declared outputs | 4e3ea04 |
| [x] H.3 Make GNU awk / GNU grep requirement explicit (`gawk`, env-provided `grep`) | 61e3534 |
| [x] H.4 Empty-input handling (flank, plot_conservation, mane_non_canonical, sample_analysis) | eabe3b8 — blastn/bedtools already handle empty input |
| [x] H.5 Wire `min_junction_reads` from config to `sample_analysis.py` (value stays 100) | b056ca8 |
| [x] H.6 Add `threads`, `resources`, `benchmark` to Snakemake rules | 5ebf8b0 — hisat2 `-p --reorder`: identical alignments (see S.4) |
| [x] H.7 SAM as `temp()`; shared no-ref index; `indexes` target | 75cca3b |
| [x] H.8 Declare all tool dependencies (`conda:` on every rule; pinned env; tool check) | 2887b78, 380905a (Snakemake 8 needs `conda` even without --use-conda) |
| [x] H.9 Minus-strand coordinate ground-truth investigation (report only, no logic change) | 2e1ec25 — confirmed; see S.1, S.2 |
| [x] H.10 Single Docker image (pinned env + lock files, static TieBrush build) | 3509624, 0e0d16a, e3d351d — arm64 + amd64 built; outputs byte-identical across arch |
| [x] H.11 Synthetic integration dataset + expected outputs + unit tests | 2e1ec25, 39d42a7 |
| [x] H.12 Sample manifest (17 ENA runs) + download rules with MD5 / partial-file handling | 594b7f4, a46044c |
| [x] H.13 Run all local tests and record results | unit 24 OK (incl. 2 expected failures); integration 31/31 on arm64 and amd64 |

Issues found while executing the workflow for the first time (all fixed):

| Fix | Commit |
|-----|--------|
| [x] H.14 awk braces in `prepare_mane` parsed as Snakemake format fields (rule could never run) | 57d52bf |
| [x] H.15 BLAST DB path hard-coded (tests would overwrite production DBs); `.nhr` sentinel breaks on multi-volume DBs | 6d97c46 |
| [x] H.16 Sorted BAMs not declared as `extract_junctions` inputs (lost BAM -> tiebrush on missing file) | b3aa129 |
| [x] H.17 Default config merged underneath `--configfile` (v42/test runs silently inherited v37 keys) | 9d6257a |
| [x] H.18 `load_config.sh` clobbered caller's `SCRIPT_DIR`; `run_pipeline.sh` could never run | a1e5840 |

### Open scientific decisions (owner) — behaviour unchanged, pinned by tests

| Item | Finding | Evidence |
|------|---------|----------|
| [x] S.1 Minus-strand MANE validation | FIXED (owner-approved 2026-11-03): MANE intron bounds now `start=min(donor_start, acceptor_start)`, `end=max(donor_end, acceptor_end)` — TieCov convention on both strands, independent of the strand label. Previously `-` used acceptor_end/donor_start (2 bp inside the intron), so minus-strand junctions were never validated. | Unit regression tests (minus validated; bounds == ground truth on both strands; bounds unchanged when strand labels are flipped); synthetic J5 now validated. Historical: all 19 conserved junctions were + strand (p ~ 2e-6) |
| [x] S.2 Strand `.` treated as minus | FIXED (owner-approved 2026-11-03; d303290, 1ccaed7, d29dcab): `+`/`-`/`.` kept distinct; `.` gets no single motif (both orientation candidates in `motif_if_plus`/`motif_if_minus`) and is excluded from strand-specific motif frequencies; MANE matching is structural on (chrom, start, end) (`match_type` later replaced, S.10); `strand_audit.tsv` quantifies unknown strand per mode and the before/after change. Upstream alignment unchanged. | Unit tests (38 OK); synthetic no-ref em set now {J5, J8} (unknown_strand) instead of empty; ref em {J5, J8} strand_confirmed; 70 checks, 31/31 steps |
| [x] S.8 Motif orientation without XS | FIXED (owner-approved 2026-11-04; 1631b8d): junctions at MANE intron coordinates are oriented by the MANE strand (GTF col 7) whatever their XS; others by XS consensus, else `orientation = unknown` (excluded from motif frequencies, counted in `strand_audit.tsv`). Previously MANE non-canonical junctions without XS (all of them in no-ref) were missing from heatmaps / bar plots / `non_canonical_distribution*`. | Unit tests 50 OK; synthetic no-ref motif table now equals ref (GA-AG, GT-TG restored); 74 checks, 32/32 steps |
| [x] S.9 Read threshold is per TieCov record | FIXED (owner-approved 2026-11-03; 3eb6257): support summed over the XS records of a structural junction before the 100-read threshold; verified exact (TieBrush merges only same-XS primary reads; TieCov adds YC to one record per read). | Unit tests; synthetic step 9b (real tiebrush/tiecov, XS removed from half the reads: 70+70 records kept as 140) |
| [x] S.10 Coordinate-only MANE matching | Owner decision 2026-11-03 (451ff50): XS not required to agree with MANE strand; `match_type` replaced by `xs_strand`/`xs_strands`/`xs_agrees_with_mane` (QC only); MANE coordinates collapsed per intron (27 shared same-strand introns in v37; 0 on both strands, which would be marked `ambiguous` and excluded). | Unit tests 43 OK; synthetic 74 checks, 32/32 steps |
| [ ] S.11 XS vs MANE strand disagreement | Examine coordinate-matched junctions with `xs_agrees_with_mane = False` after the real-data run (XS can come from annotation in ref mode, from another splice in the same read, or be absent). | `strand_audit.tsv`, `conserved_non_canonical.csv` |
| [ ] S.3 Chimp assembly identity | Historical BLAST subject NC_072398.2 belongs to RefSeq GCF_028858775.2 = NHGRI_mPanTro3-v2.1_pri; repo filename says "v2.0"; prepare_data.sh suggested GCA (NCBI: not identical). Config now pins GCF_028858775.2 + MD5. | NCBI assembly report |
| [ ] S.4 HISAT2 AS/YS tags depend on `-p` | Alignments (positions, CIGAR, flags, MAPQ, order with --reorder) identical; only AS/YS differ for non-canonical spliced reads (0 vs -12). Not used downstream. | `tests/run_synthetic_test.sh` step 9 |
| [ ] S.5 Ref-guided index genome | HPC used prebuilt `hg38c_gencode.v37`; workflow builds from GRCh38.p13 (all regions incl. alts/patches) + v37 GTF. Owner accepted rebuilding on EC2; results may differ from historical ref-mode alignment. | audit |
| [ ] S.6 Historical duplicate row | historical conserved set has 19 rows but 18 unique junctions (rows 15/16 identical, chr5:140659834-140660114) | `git show 32b9c3c:conserved_junctions.fa` |
| [ ] S.7 TieBrush `-E` semantics | TieBrush docs: `-E/--exon` groups reads with identical exon boundaries; CLAUDE.md calls it "edge-matching". Flag unchanged; wording only. | TieBrush README |
| [ ] S.12 BLAST search sensitivity | Found in the 2026-11-21 audit: `conservation_blast` gives no `-task`, so BLAST+ runs `megablast` (28-nt word, reward/penalty 1/-2; scoring line in `*_detailed_alignment.txt`), tuned for closely related sequences; `-max_target_seqs 1` keeps the first qualifying subject, not necessarily the best. Same in 2025. Disclosed as a limitation; any change (e.g. `-task blastn` sensitivity run) needs owner approval | `results/v37/conservation/em_no_ref/mouse_detailed_alignment.txt` |
| [ ] S.13 No background control for conservation | No canonical-intron (or other) reference set searched with the same settings, so the chimp/mouse contrast cannot be attributed to non-canonical status. Disclosed as a limitation; adding a control is new analysis (owner approval) | audit 2026-11-21 |
| [ ] S.14 ERR188060 alignment rate | 88.60 % overall alignment rate vs 94.87-98.01 % for the other 16 samples (no-ref). Not investigated | `logs/v37/align_no_ref_*.log` |

### Phase 2c Tasks (no-ref-only execution, AWS preparation) — owner request 2026-11-04

| Task | Notes |
|------|-------|
| [x] N.1 Ignore local credential files (`aws_secrets/`, `.aws/`, `*.pem`, `*.key`, `credentials*`, `.env*`) | No credential file or AKIA/private-key pattern in any commit of the history |
| [x] N.2 Downstream analysis single-mode and input-driven | CLIs take one junction BED / seqs table / BLAST table and explicit outputs; `--alignment-mode` is a figure label only (replaces the `"no_ref" in path` test, which mislabelled outputs when `run_name` contained `no_ref`); Snakemake downstream rules per mode (and style); `strand_audit.tsv` per mode. Synthetic outputs byte-identical to before, PNGs included; per-mode audits concatenate to the old table |
| [x] N.3 `alignment_modes` config key (default `["ref", "no_ref"]`) | `--config 'alignment_modes=[no_ref]'` defines no ref rule at all (no ref index, alignment or output); synthetic step 11: no-ref-only run byte-identical to the no-ref part of a dual run; adding ref later plans only ref jobs; `tests/check_real_run.py` for real-data invariants |
| [x] N.4 Manual AWS runbook | `docs/aws_no_ref_runbook.md` (S3 data staging, one-sample pilot, full no-ref run, cleanup) |
| [x] N.5 Strand-aware donor/acceptor labels in conservation plots | Found in the v37 no-ref review (2026-11-08): `plot_conservation.py` labelled `junctionN_start` as donor and `_end` as acceptor on both strands; after S.1, 8 of 21 no-ref junctions are on `-`, so their labels were swapped (E-values were correct). Labels now follow the MANE strand of `conserved_non_canonical.csv` (new `--junctions-csv`); legend order fixed to donor, acceptor. `figures/v37/{chimp,mouse}_eval_no_ref.png` regenerated from the existing BLAST tables: junctions, E-values and bar heights identical, only the 16 chimp / 4 mouse minus-strand labels changed |
| [x] N.6 Finalize the v37 no-ref stage | Results, provenance and comparison with the 2025 report in `docs/no_ref_results_v37.md` (all differences explained by S.1, S.2/S.8, S.9; the 2025 rules applied to this run's TieCov BED reproduce the 2025 Fig. 4b exactly); report replacement text in `docs/report_errata_2025.md`; runbook status table and bucket name (`nc-splice`, us-east-2). AWS: instance terminated 2026-11-07, data volume deleted 2026-11-08 after verifying the S3 archive. Ref mode, v42 and S.11 remain open (optional) |
| [x] N.7 Conservation-plot axis label | `plot_conservation.py` drew raw E-values on a log axis labelled `log_2(E-value)` (also in 2025); label now `E-value (log scale)` (owner-approved 2026-11-29). Snapshot figures regenerated in the pinned image from the unchanged BLAST tables, `MD5SUMS` updated, previous version in `1eff629`; no-hit junctions documented |

### Phase 2d Tasks (release and reanalysis addendum) — owner request 2026-11-21, release scope 2026-11-29

Release `v1.0.0-no-ref` (dev -> main PR, merge commit): v37 no-ref only. Deferred: ref mode, v42, S.11-S.14, R.4, R.5 (do not block the release).

Scope: a 4-6 page *Computational Reanalysis and Reproducibility Addendum* to the 2025 report (no-ref, v37), drafted in a separate Overleaf project (Overleaf Git repo = editable source; approved snapshots copied to `reports/addendum/`; no submodule/subtree). No pipeline change, no new AWS analysis.

| Task | Notes |
|------|-------|
| [x] R.1 Stage A: documentation cleanup | condensed `docs/methodology.md` and `docs/aws_no_ref_runbook.md`; cross-references; BLAST caveats (S.12) and limitations (S.12-S.14) in methodology/results; "MANE-matched" wording; CLAUDE.md tree and tiers; v42 config comment; README links |
| [x] R.2 Stage A: root-anchored `.gitignore` | `/results/`, `/figures/`, `/logs/` (the unanchored `figures/` also ignored report and snapshot figures); global ignores for BAM/SAM/bedgraph/HISAT2 index/FASTQ |
| [x] R.3 Stage A: `results_snapshot/v37_no_ref/` | final no-ref tables, BLAST results, figures, run provenance, per-sample alignment summary, `MD5SUMS` |
| [ ] R.4 (deferred) Original 2025 report under `reports/original/` (directory not created yet) | PDF is an online-only OneDrive file; could not be read on 2026-11-21 or 2026-11-29 (OneDrive client not running). Abstract (17/18 samples) still to be checked |
| [ ] R.5 (deferred) Stage B: LaTeX addendum (Overleaf) | after the owner clones the Overleaf repo; tables generated read-only from verified result files |
| [x] R.7 Release preparation (2026-11-29) | README landing page, errata conclusions aligned with S.12/S.13, stale references fixed, validation rerun |
| [ ] R.6 Stage C: publication | final diff review, credential/large-file check, commits; push to GitHub/Overleaf only with explicit approval |

### Phase 3 Tasks (AWS EC2 Validation)

Superseded (2026-11-21): executed instead as Phase 2c (N.4 runbook, N.6 v37 no-ref run on EC2 with the Docker image on Ubuntu 24.04 rather than conda on 22.04; `config.ec2.yaml` was not needed). Kept for history.

| Task | Notes |
|------|-------|
| 3.1 Launch EC2 instance, mount EBS, install conda | One-time setup |
| 3.2 Install all tools via `envs/nc-splice.yaml` + manual tiebrush build | Document exact commands in README |
| 3.3 Download test data and reference genomes | Document download URLs |
| 3.4 Edit `config.yaml` for EC2 paths | Commit a `config/config.ec2.yaml` template |
| 3.5 Run `bash run_pipeline.sh all` on test data | Validate linear runner |
| 3.6 Run `snakemake --cores 4 --use-conda` on test data | Validate Snakemake runner |
| 3.7 Retrieve and verify figures | Compare with reference figures |
| 3.8 Document setup in README | Update README with EC2-specific section |
| 3.9 Terminate instance | Clean up |

---

## 7. Definition of Done

The project is complete when all of the following are true:

(Original list, kept for history. The `v1.0.0-no-ref` release covers v37 no-ref with Docker; `--use-conda`, an
end-to-end real-data `run_pipeline.sh` run, Ubuntu 22.04 and ref-mode figures are outside it.)

- [ ] No important hard-coded machine-specific paths exist in any script or shell file
- [ ] All parameters (paths, thresholds, sample list) are exposed through `config/config.yaml` or CLI arguments
- [ ] `bash run_pipeline.sh all` runs the complete pipeline from start to finish without manual intervention
- [ ] `snakemake --cores N --use-conda` reproduces identical results
- [ ] Snakemake resumes correctly (`--rerun-incomplete`) after a simulated interruption at each major step
- [ ] All output files are written to documented, deterministic locations under `results/` and `figures/`
- [ ] A small test dataset (≤2 samples, chr22 or equivalent) is included and documented
- [ ] The pipeline completes successfully on a fresh AWS EC2 Ubuntu 22.04 instance
- [ ] Result figures match the original report figures for the same inputs
- [ ] `DEVELOPMENT_PLAN.md` is updated with completed items ✓ after each phase
- [ ] Biological thresholds (100-read minimum junction support, 50 bp flanking window, 1e-5 BLAST e-value, 1e-40/1e-10 interpretation thresholds) are unchanged and documented in `config.yaml`

---

## Implementation Progress

- [x] Audit (Phase 0): repository audit complete — see this document
- [x] Phase 1: Refactor — tasks 1.1–1.13 complete (commits 7ef7c7d–4fb1755 on dev);
      tasks 1.14 (test dataset) and 1.15 (end-to-end validation) pending real data
- [x] Phase 2: Snakemake — `workflow/Snakefile` complete (tasks 2.1–2.9); dry-run (2.10) and
      test-data validation (2.11) deferred to EC2 (Snakemake not installed locally)
- [x] Phase 2b/2c: hardening, Docker image, tests, strand fixes (S.1, S.2, S.8, S.9, S.10), no-ref-only
      execution (see tables above)
- [x] Phase 3: AWS EC2 validation, done as the v37 no-ref run of 2026-11-07 (N.6)
- [ ] Phase 2d: release preparation done (R.7); GitHub publication pending approval (R.6); R.4-R.5 deferred

Note (2026-11-21): the Phase 1/2 lines above are historical; 1.14, 1.15, 2.10 and 2.11 were completed
later (see the Phase 1 and Phase 2 task tables).
