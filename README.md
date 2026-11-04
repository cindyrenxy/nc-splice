# Detecting Non-Canonical Splicing Events in RNA-Seq Data
Splicing is a critical post-transcriptional process in metazoans that contributes to proteomic diversity and cellular function. While the majority of splicing events follow the canonical GT-AG motif, non-canonical splicing events have been observed and may carry important biological implications. In this project, I identified non-canonical splice sites present in the MANE annotation and validated a subset of these junctions using RNA-sequencing data from the Geuvadis consortium. I then assessed the species conservation of validated splice sites in _Pan troglodytes_ (chimpanzee) and _Mus musculus_ (mouse), finding strong conservation in chimpanzee but poor conservation in mouse. Taken together, the findings of this project highlight the presence and biological relevance of low-frequency non-canonical splicing events in biological samples. Furthermore, they underscore the need for complementary methods beyond alignment-guided detection to distinguish true non-canonical events from transcriptional and alignment noise.


## Workflow overview

One Snakemake workflow (`workflow/Snakefile`) runs every stage, from public raw data to figures:

| Stage | Rules | Notes |
|---|---|---|
| Data preparation | `download_fastq`, `verify_fastq_md5`, `download_{genome,annotation,chimp,mouse}` | 17 Geuvadis runs from `config/samples.tsv` (ENA), MD5-verified, resumable |
| Indexes | `build_index_ref` (HISAT2 `--ss/--exon`, ~200 GB RAM), `build_index_no_ref`, `build_blast_db` | annotation-independent indexes are shared across runs |
| MANE | `prepare_mane`, `mane_analysis` | MANE Select splice pairs from the GENCODE GTF |
| Alignment | `align` (HISAT2, ref-guided and no-ref), `sort_bam`, `write_bam_list` | SAMs are `temp()` |
| Junctions | `extract_junctions` | TieBrush merge (default and `-E`), MANE gene filter, TieCov |
| Analysis | `sample_analysis` (>= `min_junction_reads` = 100), `mane_non_canonical`, `mane_validated` | |
| Conservation | `flank_junctions` (±50 bp), `conservation_blast` (BLASTN, E <= 1e-5), `plot_conservation` | chimp + mouse |

Targets for running the stages separately (e.g. on different EC2 instances):
`snakemake download`, `snakemake indexes`, `snakemake` (everything).

Biological parameters live in `config/config.yaml` under
`# --- Biological parameters (do NOT change silently) ---` and must not be changed
without discussion (see `CLAUDE.md`).

**Samples:** 17 Geuvadis runs (ERR188023 … ERR188078; see `config/samples.tsv`). Earlier versions
of this README said 18; the analysis scripts have always processed these 17.

## Docker (recommended)

A single image contains every tool at a pinned version (`envs/nc-splice.yaml` + per-architecture
lock files) plus TieBrush/TieCov 0.0.7 built from source. The image holds software only; the
repository and all data are bind-mounted.

```bash
# Build for the host architecture (Apple Silicon -> linux/arm64; EC2 x86_64 -> linux/amd64)
docker build -t nc-splice:dev .

# Verify tools and versions
docker run --rm -v "$PWD:/work" nc-splice:dev bash shell/check_tools.sh

# Run the workflow (repo mounted at /work; mount a data volume too if paths point outside the repo)
docker run --rm -v "$PWD:/work" -v /data:/data --user "$(id -u):$(id -g)" \
    nc-splice:dev snakemake --cores 16 --resources mem_mb=120000 downloads=4
```

Architecture: both `linux/amd64` and `linux/arm64` builds use identical tool versions (see the
lock files). TieBrush has no bioconda package and is compiled in the image as a static binary,
so it works on either architecture. On an Apple Silicon Mac, build natively for local testing;
to produce the EC2 image from a Mac use `docker build --platform linux/amd64 ...` (emulated,
slower), or build directly on the EC2 instance.

Without Docker: `conda env create -f envs/nc-splice.yaml` (or install from the lock file),
build TieBrush from https://github.com/alevar/tiebrush (commit `e209a95`), then
`snakemake --cores N --use-conda`.

## Configurations

| File | Purpose |
|---|---|
| `config/config.yaml` | primary run: GENCODE v37 (`run_name: v37`) |
| `config/config.v42.yaml` | GENCODE v42 run; differs only in annotation identity keys |
| `config/config.synthetic.yaml` | synthetic integration test (tiny genome, 2 samples) |
| `config/samples.tsv` | sample manifest: ENA accession, sample alias, per-mate URL / MD5 / size |

Outputs go to `results/{run_name}/`, `figures/{run_name}/`, `logs/{run_name}/` (benchmarks in
`logs/{run_name}/benchmarks/`). Shared, annotation-independent data: `data/refs/`,
`data/indexes/hisat2_no_ref/`, `data/blast_db/`.

`run_pipeline.sh` is a linear (non-Snakemake) alternative that produces the same results;
`prepare_data.sh` is superseded by `snakemake download` (no MD5 verification).

## Tests

```bash
# Unit tests (strand/coordinate ground truth, thresholds, cache, empty inputs, downloads)
docker run --rm -v "$PWD:/work" nc-splice:dev python -m unittest discover -s tests/unit -v

# Synthetic integration test: full workflow on a generated genome with known junctions,
# ground-truth checks, reruns, SIGKILL + --rerun-incomplete, download stage via file:// URLs
docker run --rm -v "$PWD:/work" nc-splice:dev bash tests/run_synthetic_test.sh
```

The synthetic dataset (`tests/synthetic/make_synthetic.py`, regenerated deterministically) has
13 designed junctions on both strands (canonical GT-AG / GC-AG / AT-AC, non-canonical above and
below the 100-read threshold, an unannotated junction, and a non-MANE gene). Expected outcomes are
written to `tests/synthetic/data/expected.json` and checked by `tests/synthetic/check_outputs.py`.

## Strand handling (S.1 / S.2, fixed 2026-11-03)

- **Coordinates.** Junctions are compared on the structural key `(chrom, intron_left,
  intron_right)` in the TieCov junction-BED convention `[intron_start0, intron_end)`. MANE
  intron bounds are derived without the strand label (previously minus-strand MANE introns were
  2 bp inside the intron and were never validated).
- **Strand states.** `+`, `-` and `.` are kept distinct. TieCov writes `.` when HISAT2 set no `XS`
  tag (non-canonical junctions not annotated in the index). `.` records get no single motif:
  `donor`/`acceptor` are `.` in `filtered_splice_pair_seqs.txt`, and both orientation candidates
  are written to `motif_if_plus` / `motif_if_minus`. Strand-specific motif frequencies (heatmaps,
  MANE-type bar plots, non-canonical box plots) exclude `.` records.
- **MANE matches.** `conserved_non_canonical.csv` lists every coordinate match with a
  `match_type`: `strand_confirmed` (a record on the MANE strand), `unknown_strand` (only `.`:
  a coordinate match, **not** evidence of transcription from the MANE strand) or
  `strand_conflict`. `donor-acceptor` is the MANE annotation motif.
- **Audit.** `results/{run}/junctions/strand_audit.tsv` quantifies unknown strand per mode
  (records, unique junctions and read support, each with its own denominator), strand-state
  collisions, match types, and the before/after change against the pre-fix logic.

