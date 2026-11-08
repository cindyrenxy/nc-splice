# Methodology

How the nc-splice analysis works, as implemented in `workflow/Snakefile`, `scripts/` and
`shell/`. This document describes methods and conventions only; it does not report results.

The biological parameters below are fixed in `config/config.yaml` under
`# --- Biological parameters (do NOT change silently) ---`; see `CLAUDE.md` before changing any.

| Parameter | Value | Used by |
|---|---|---|
| `min_junction_reads` | 100 reads, summed over the XS records of one structural junction | `scripts/sample_analysis.py` |
| `flank_bp` | 50 bp on each side of each splice site | `scripts/flank_conserved_junction.py` |
| `blast_evalue` | 1e-5 | `conservation_blast` (BLASTN) |
| `strong_conservation_threshold` | 1e-40 | `scripts/plot_conservation.py` (reference line) |
| `moderate_conservation_threshold` | 1e-10 | `scripts/plot_conservation.py` (reference line) |
| Canonical pairs | GT-AG, GC-AG, AT-AC | `scripts/mane_validated_junction.py`, `scripts/mane_non_canonical_type_distribution.py` |
| Samples | ERR1880{23,25,28,30,31,33,34,35,36,37,40,42,44,57,60,66,78} | `config/config.yaml`, `config/samples.tsv` |
| TieBrush `-E` | on for the edge-matching style | `extract_junctions` |

## 1. Inputs

- **Reads:** 17 paired-end Geuvadis runs from ENA, MD5-checked against `config/samples.tsv`
  (`verify_fastq_md5`; alignment depends on the MD5 markers).
- **Genome:** GENCODE GRCh38.p13 `genome.fa` (the "ALL" sequence set).
- **Annotation:** one GENCODE GTF per run (`annotation_gtf`; v37 for `run_name: v37`).
- **Conservation targets:** chimpanzee RefSeq GCF_028858775.2 (stored as `mPanTro3-v2.0.fa`) and
  mouse GRCm39 (GENCODE M27).

References are downloaded with their published MD5 checked before decompression
(`shell/fetch_verified.sh`).

## 2. MANE Select introns

`prepare_mane` keeps the GTF `exon` records tagged `MANE_Select` (`mane.gtf`) and writes a gene
BED of the MANE genes (`mane.genes.bed`, 0-based start).

`mane_analysis` (`scripts/helpers.py`) sorts each transcript's exons by start and takes every pair
of consecutive exons as one intron. The two splice-site dinucleotides are the first two and the
last two intron bases; on the minus strand donor and acceptor are swapped and read as the reverse
complement. `splice_sites.mane.csv` stores, per intron, chromosome, strand (GTF column 7), donor,
acceptor, transcript ID and the 0-based half-open window of each dinucleotide.
`splice_pair_analysis.csv` counts MANE introns per donor-acceptor pair (one count per transcript
intron).

## 3. Alignment

`align` runs HISAT2 with default scoring on each read pair set:
`hisat2 -p <threads> --reorder -x <index> -1 R1 -2 R2`. `--reorder` keeps record order independent
of the thread count. Two indexes give the two **alignment modes**:

- `ref`: `hisat2-build --ss --exon` with splice sites and exons from the run's GTF (annotation-
  dependent; stored under `results/{run}/alignment/hisat2_index_ref/`).
- `no_ref`: `hisat2-build` on the genome only (annotation-independent; shared under
  `data/indexes/hisat2_no_ref/`).

`sort_bam` sorts and indexes each SAM (`samtools sort`, `samtools index`); the SAM is temporary.

## 4. Junction extraction

For each mode, `extract_junctions` merges the sorted BAMs of all samples with TieBrush, in two
styles:

- `default`: `tiebrush -o merged_default.bam <bam_list>`
- `edge_matching`: `tiebrush -E -o merged.bam <bam_list>`

The merged BAM is restricted to MANE gene bodies (`samtools view -L mane.genes.bed`), and TieCov
writes the junction BED of that filtered BAM (`filtered.out.junctions.bed`). The edge-matching
style also writes the junction BED of the unfiltered merge (`out.junctions.bed`); it is not used
downstream.

All counts are TieBrush-merged over all samples of one mode; there is no per-sample threshold and
nothing is combined across modes.

## 5. Junction identity, read support and strand

These conventions are pinned by `tests/unit/test_strand_coordinates.py`,
`tests/unit/test_sample_analysis.py`, `tests/unit/test_strand_audit.py`,
`tests/synthetic/check_outputs.py` and `tests/synthetic/check_xs_split.py`.

- **Identity.** A junction is the structural key `(chrom, intron_left, intron_right)` in the
  TieCov junction-BED convention `[intron_start0, intron_end)`: 0-based first intron base,
  exclusive end. MANE intron bounds are the outer edges of the two dinucleotide windows, derived
  without the strand label, so they use the same convention on both strands.
- **Read support.** TieCov writes one record per `(start, end, XS strand)`. TieBrush keeps primary
  mapped reads only and merges a read only with reads of the same XS strand, so each read is in
  exactly one record. `sample_analysis.py` sums the records (`+`, `-`, `.`) of a structural
  junction and applies `min_junction_reads` to the sum.
- **MANE matching.** A junction matches a MANE intron when the coordinates are equal, whatever its
  XS strand. `strand` and `donor-acceptor` of a matched junction are the MANE transcript's (GTF
  column 7). Coordinates shared by several MANE transcripts on one strand are reported once
  (`transcript_id` joined by `,`). Coordinates annotated on both strands get
  `donor-acceptor = ambiguous` and are excluded from the non-canonical set.
- **Motif orientation.** Each junction's `donor`/`acceptor` are read in the orientation given by
  `strand`, recorded in `orientation`:
  - `mane`: the coordinates are a MANE intron; MANE transcript strand, whatever the XS states;
  - `xs`: not a MANE intron; the XS consensus (`+` or `-`);
  - `unknown`: neither; `strand`, `donor` and `acceptor` are `.`, and both candidates are kept in
    `motif_if_plus` / `motif_if_minus`.
  No other source of strand is used. Unknown-orientation junctions are excluded from motif
  frequencies and counted in `strand_audit.tsv`.
- **XS strand (QC only).** HISAT2 sets XS per read from a canonical motif of any splice in the
  read, or from an annotated splice site (ref index only); never from read orientation.
  `xs_strand` is the consensus of the summed records (`+` or `-` when it is the only stranded
  state, otherwise `.`); `xs_strands` lists the states present; `xs_agrees_with_mane` compares
  `xs_strand` with the MANE strand. None of these fields filters junctions.

## 6. Motif frequencies and the non-canonical set

Per mode and style, `sample_analysis_{mode}_{style}`:

1. Writes one row per structural junction with summed support `>= min_junction_reads` and its
   motif (`filtered_splice_pair_seqs.txt`).
2. Sums read support per donor-acceptor pair over junctions of known orientation
   (`filtered_splice_pair_analysis.csv`, read-weighted). Each structural junction contributes once.
   The script also drops rows with fewer than 5 reads, which has no effect above the 100-read
   threshold.
3. Keeps the pairs that also occur in MANE (`filtered_splice_pair_selected.csv`).

`mane_validated_{mode}` matches the **edge-matching** table to MANE introns (section 5) and keeps
matched junctions whose MANE donor-acceptor pair is not canonical:
`junctions/{mode}/edge_matching/conserved_non_canonical.csv`.

`mane_non_canonical_{mode}` plots the read support of edge-matching junctions whose motif is a
non-canonical pair type found in MANE.

## 7. Conservation

- `flank_junctions` writes, for each junction in `conserved_non_canonical.csv` (numbered in file
  order), two BED windows of `±flank_bp` around the intron bounds: `[start - 50, start + 50)`
  named `junction{i}_start` and `[end - 50, end + 50)` named `junction{i}_end` (genomic left and
  right ends of the intron).
- `conservation_blast` extracts the windows from the human genome (`bedtools getfasta -name`,
  plus-strand sequence) and searches each species database:
  `blastn -evalue 1e-5 -outfmt 6 -max_target_seqs 1`. A second search per species writes
  pairwise alignments (`-outfmt 0`, default E-value) for inspection only.
- `plot_conservation_{mode}` plots the E-value of each tabular hit per junction and draws
  reference lines at 1e-40 and 1e-10. The thresholds are interpretation guides; no hit is filtered
  by them. Donor and acceptor follow the transcript strand (`strand` of the
  `conserved_non_canonical.csv` row `i` that `junction{i}` was flanked from): on `+` the `start`
  window is the donor and the `end` window the acceptor; on `-` the reverse. Until 2026-11-08 the
  `start` window was labelled donor on both strands, which swapped the labels of minus-strand
  junctions (E-values were unaffected).

## 8. Alignment-mode independence

`alignment_modes` selects which HISAT2 branches exist. Every downstream rule reads only its own
mode's junction BEDs, plus the shared MANE tables, genome and BLAST databases. The mode is passed
to the scripts as a figure label only (`--alignment-mode`), never as a switch in the analysis.
A deselected mode has no rules, so none of its files can be built, and adding a mode later in
the same `run_name` adds only that mode's jobs. The synthetic test checks that a no-ref-only run
gives the same no-ref outputs as a run with both modes.

## 9. QC: `strand_audit.tsv`

One table per mode (`results/{run}/junctions/{mode}/strand_audit.tsv`), with rows for
`{mode}_default` and `{mode}_em`. Columns: `mode, level, subset, metric, unit, numerator,
denominator, percent`. Units are never mixed within a row: `records` (TieCov records),
`unique_junctions` (structural junctions), `mane_introns` (unique MANE intron coordinates) and
`reads` (summed support).

| Level | Source | Metrics |
|---|---|---|
| `all_records` | `filtered.out.junctions.bed`, every record, no threshold | XS-unknown records, junctions and reads; junctions split across XS states; junctions with both `+` and `-` records; junctions passing the threshold; junctions passing only when XS states are summed |
| `analysis_set`, subset `all` | `filtered_splice_pair_seqs.txt` | junctions and reads per orientation (`mane`, `xs`, `unknown`); junctions without XS consensus |
| `analysis_set`, subsets `all_mane`, `non_canonical_mane` | MANE introns | MANE introns; in several transcripts; on both strands; coordinate matches; minus-strand matches; `xs_agrees_with_mane` |

Rows prefixed `legacy_` (and `change_coordinate_matches`) re-implement the matching logic used
before the coordinate fix of 2026-11-03 (per-record threshold, minus-strand MANE bounds 2 bp
inside the intron, `.` read as minus, merge on motif), for before/after comparison only.

`tests/check_real_run.py` checks the invariants of a real run: one row per structural junction,
every count `>= min_junction_reads` and equal to the sum of its TieCov records, orientation in
`mane`/`xs`/`unknown`, and every MANE-intron junction oriented by the MANE strand with the MANE
motif.

## Output fields

**`filtered_splice_pair_seqs.txt`** (tab-separated, one row per structural junction)

| Column | Meaning |
|---|---|
| `chrom` | Chromosome |
| `strand` | Orientation used for the motif (`+`, `-`, `.` if unknown) |
| `donor`, `acceptor` | Dinucleotides in that orientation (`.` if unknown) |
| `count` | Read support summed over XS records |
| `attribute` | `junction_id` (TieCov IDs), `junction_start`, `junction_end` (intron bounds) |
| `motif_if_plus`, `motif_if_minus` | Motif read on each strand |
| `xs_strand`, `xs_strands` | XS consensus; XS states present |
| `orientation` | `mane`, `xs` or `unknown` |

**`conserved_non_canonical.csv`** (tab-separated): `chrom`, `start`, `end` (intron bounds),
`donor-acceptor` and `strand` (MANE), `transcript_id` (MANE, `,`-joined if shared), `count`,
`xs_strand`, `xs_strands`, `xs_agrees_with_mane`.

**`{chimp,mouse}_blast_results.tsv`**: BLAST tabular format 6 without header (`qseqid sseqid
pident length mismatch gapopen qstart qend sstart send evalue bitscore`); `qseqid` is
`junction{i}_{start|end}::chrom:from-to`.
