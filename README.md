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

## Known scientific issues (open, not changed)

These are pinned by tests and documented in `DEVELOPMENT_PLAN.md`; fixing them changes results
and needs an explicit decision:

1. **Minus-strand MANE junctions are never validated.** `scripts/mane_validated_junction.py`
   computes minus-strand MANE coordinates 2 bp inside the intron on both sides, so they cannot
   match TieCov junctions. All 19 historical conserved junctions are plus-strand MANE introns.
2. **Strand-unknown junctions are classified as minus strand.** HISAT2 sets no `XS` tag for
   non-canonical junctions unless the site is annotated in the index; TieCov then reports strand
   `.`, and `scripts/sample_analysis.py` reverse-complements those dinucleotides. Plus-strand
   non-canonical junctions in no-reference mode (and unannotated ones in reference mode) are
   therefore mislabelled.
