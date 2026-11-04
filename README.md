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
| Analysis | `sample_analysis_{mode}_{style}` (>= `min_junction_reads` = 100), `mane_non_canonical_{mode}`, `mane_validated_{mode}`, `strand_audit` | one alignment mode per job |
| Conservation | `flank_junctions` (±50 bp), `conservation_blast` (BLASTN, E <= 1e-5), `plot_conservation_{mode}` | chimp + mouse |

Targets for running the stages separately (e.g. on different EC2 instances):
`snakemake download`, `snakemake indexes`, `snakemake` (everything).

### Alignment modes

`alignment_modes` (config; default `["ref", "no_ref"]`) selects the HISAT2 branches. Each mode
is analysed on its own: the downstream rules and scripts read only that mode's junction BEDs plus
the shared MANE tables, genome and BLAST databases, and receive the mode only as a figure label.
A deselected mode has no rules at all, so none of its jobs or files can be built.

```bash
# no-ref only: genome-only HISAT2 index, no ref index (~200 GB RAM) and no ref alignment
snakemake --configfile config/config.yaml --config 'alignment_modes=[no_ref]' --cores 16
```

Put targets before `--config` (it takes every following word as a key=value pair) and always pass
`--configfile` with `--config`. Outputs keep their names and paths; adding `ref` later in the
same `run_name` only adds ref jobs. `strand_audit.tsv` is written per mode
(`results/{run}/junctions/{mode}/strand_audit.tsv`; rows `{mode}_default`, `{mode}_em`).
Every figure is single-mode; there are no cross-mode plots. AWS walkthrough for the no-ref
analysis: [`docs/aws_no_ref_runbook.md`](docs/aws_no_ref_runbook.md).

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

`run_pipeline.sh` is a linear (non-Snakemake) alternative that produces the same results for
both alignment modes (it has no alignment-mode selection; use Snakemake for one mode);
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

## Junction identity, read support and strand (2026-11-03)

- **Identity.** A junction is the structural key `(chrom, intron_left, intron_right)` in the
  TieCov junction-BED convention `[intron_start0, intron_end)`. MANE intron bounds are derived
  without the strand label (S.1).
- **Read support.** TieCov writes one record per `(start, end, XS strand)`. TieBrush keeps primary
  mapped reads only and merges a read only with reads of the same XS strand, so each read is in
  exactly one record. `sample_analysis.py` sums the records of a structural junction and applies
  `min_junction_reads` (100) to the sum. The count is, as before, the TieBrush-merged count over
  all samples of one alignment mode; nothing is combined across modes.
- **MANE matching.** A junction matches a MANE intron when the coordinates are equal, whatever its
  XS strand (`+`, `-`, `.`). `strand` and `donor-acceptor` in `conserved_non_canonical.csv` are the
  MANE transcript's (GTF column 7). Coordinates shared by several MANE transcripts are reported
  once (`transcript_id` joined by `,`); coordinates annotated on both strands get
  `donor-acceptor = ambiguous` and are left out of the non-canonical set.
- **Motif orientation.** `donor`/`acceptor` in `filtered_splice_pair_seqs.txt` are read in the
  orientation given by `strand`, recorded in `orientation`: `mane` (coordinates are a MANE intron:
  MANE transcript strand, whatever the XS states), `xs` (no MANE intron: XS consensus) or
  `unknown` (neither; `strand`/`donor`/`acceptor` are `.`, both candidates in `motif_if_plus` /
  `motif_if_minus`). Unknown-orientation junctions are excluded from the motif-frequency figures
  and counted in `strand_audit.tsv`. Each structural junction is one row, so it contributes once
  to the read-weighted motif counts.
- **XS strand (QC only).** XS is set per read by HISAT2 from a canonical motif of any splice in
  the read, or from an annotated splice site (ref index only); never from read orientation.
  `xs_strand` is the consensus of the summed records (`.` if none or `+` and `-` both),
  `xs_strands` lists the states, `xs_agrees_with_mane` compares it with the MANE strand. None of
  them filters.
- **QC table.** `results/{run}/junctions/{mode}/strand_audit.tsv` (per mode, explicit units and
  denominators): XS-unknown fractions, junctions split across XS states, junctions passing only
  when summed, coordinate matches, `xs_agrees_with_mane`, and the pre-fix (legacy) comparison.
