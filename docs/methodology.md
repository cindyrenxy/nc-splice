# Methodology

How the nc-splice analysis works, as implemented in `workflow/Snakefile`, `scripts/` and `shell/`.
Methods and conventions only; results are in [`no_ref_results_v37.md`](no_ref_results_v37.md).

Fixed parameters (`config/config.yaml`, under `# --- Biological parameters (do NOT change
silently) ---`; see [`CLAUDE.md`](../CLAUDE.md) before changing any): `min_junction_reads` 100,
`flank_bp` 50, `blast_evalue` 1e-5, `strong_conservation_threshold` 1e-40 and
`moderate_conservation_threshold` 1e-10 (plot reference lines only). Canonical pairs: GT-AG,
GC-AG, AT-AC. Samples: ERR1880{23,25,28,30,31,33,34,35,36,37,40,42,44,57,60,66,78}.

## 1. Inputs

- **Reads:** 17 paired-end Geuvadis runs (ENA), MD5-checked against `config/samples.tsv`.
- **Genome:** GENCODE GRCh38.p13 `genome.fa` (the "ALL" sequence set).
- **Annotation:** one GENCODE GTF per run (`annotation_gtf`; v37 for `run_name: v37`).
- **Conservation targets:** chimpanzee RefSeq GCF_028858775.2 (file `mPanTro3-v2.0.fa`) and mouse
  GRCm39 (GENCODE M27). All references are MD5-checked before decompression.

## 2. MANE Select introns

`prepare_mane` keeps GTF `exon` records tagged `MANE_Select` and writes a BED of the MANE gene
bodies (`mane.genes.bed`). `mane_analysis` sorts each transcript's exons by start and takes each
pair of consecutive exons as one intron. The splice-site dinucleotides are the first two and last
two intron bases; on the minus strand donor and acceptor are swapped and reverse-complemented.
The strand is the MANE transcript's (GTF column 7). `splice_sites.mane.csv` lists every intron;
`splice_pair_analysis.csv` counts MANE introns per donor-acceptor pair.

## 3. Alignment

`hisat2 -p <threads> --reorder -x <index> -1 R1 -2 R2` with default scoring; samples are sorted and
indexed with samtools. Two indexes define the two **alignment modes**, each analysed on its own:

- `ref`: `hisat2-build --ss --exon` with splice sites and exons from the run's GTF (annotation-dependent).
- `no_ref`: `hisat2-build` on the genome only (annotation-independent, shared by all runs).

`alignment_modes` selects which modes exist. Downstream rules read only their own mode's junction
files plus the shared MANE tables, genome and BLAST databases; the mode is passed to scripts as a
figure label only, never as an analysis switch. Nothing is combined across modes.

## 4. Junction extraction

Per mode, TieBrush merges the sorted BAMs of all samples in two styles: `default` and
`edge_matching` (`tiebrush -E`). The merged BAM is restricted to MANE gene bodies
(`samtools view -L mane.genes.bed`), and TieCov writes its junction BED
(`filtered.out.junctions.bed`). All read counts are therefore merged over all samples of one mode;
there is no per-sample threshold.

## 5. Junction identity, read support and strand

Four quantities are kept separate: genomic coordinates (identity), read counts (support), the
MANE transcript strand (motif of annotated introns) and the read-level XS tag (QC). Pinned by
`tests/unit/test_{strand_coordinates,sample_analysis,strand_audit}.py` and
`tests/synthetic/check_{outputs,xs_split}.py`.

- **Identity.** A junction is the structural key `(chrom, intron_left, intron_right)` in the TieCov
  junction-BED convention `[intron_start0, intron_end)`: 0-based first intron base, exclusive end.
  MANE intron bounds are the outer edges of the two dinucleotide windows, derived without the
  strand label, so both strands use the same convention.
- **Read support.** TieCov writes one record per `(start, end, XS strand)`. TieBrush keeps primary
  mapped reads and merges a read only with reads of the same XS strand, so each read is in exactly
  one record. The records (`+`, `-`, `.`) of a structural junction are summed, and
  `min_junction_reads` (100) is applied to the sum.
- **MANE matching.** A junction matches a MANE intron when the coordinates are equal, whatever its
  XS strand. A matched junction takes `strand` and `donor-acceptor` from the MANE transcript.
  Coordinates shared by several MANE transcripts on one strand are reported once (`transcript_id`
  joined by `,`); coordinates annotated on both strands get `donor-acceptor = ambiguous` and are
  excluded from the non-canonical set.
- **Motif orientation** (`orientation` column). `mane`: the coordinates are a MANE intron, so the
  MANE strand is used whatever the XS states. `xs`: not a MANE intron; the XS consensus (`+` or
  `-`). `unknown`: neither; `strand`, `donor` and `acceptor` are `.`, and both readings are kept in
  `motif_if_plus` / `motif_if_minus`. No other source of strand is used. Unknown-orientation
  junctions are excluded from motif frequencies.
- **XS strand (QC only).** HISAT2 sets XS from a canonical motif of a splice in the read, or from an
  annotated splice site (ref index only), never from read orientation. `xs_strand` is the
  consensus of the summed records (`+` or `-` when it is the only stranded state present, else `.`);
  `xs_strands` lists the states present; `xs_agrees_with_mane` compares `xs_strand` with the MANE
  strand. None of these filters junctions.

## 6. Motif frequencies and the non-canonical set

Per mode and style, `sample_analysis_{mode}_{style}` writes one row per structural junction with
summed support ≥ 100 (`filtered_splice_pair_seqs.txt`), sums read support per donor-acceptor pair
over junctions of known orientation (`filtered_splice_pair_analysis.csv`, read-weighted, each
junction counted once; a further 5-read floor has no effect above 100), and keeps the pairs that
also occur in MANE (`filtered_splice_pair_selected.csv`).

`mane_validated_{mode}` matches the **edge-matching** table to MANE introns by coordinates
(section 5) and keeps matched junctions whose MANE donor-acceptor pair is not GT-AG, GC-AG or
AT-AC: `junctions/{mode}/edge_matching/conserved_non_canonical.csv`. `mane_non_canonical_{mode}`
plots the read support of edge-matching junctions whose motif is a non-canonical pair type found
in MANE.

## 7. Conservation

- **Flanks.** For junction `i` of `conserved_non_canonical.csv` (file order), two windows of
  ±`flank_bp` around the intron bounds: `[start - 50, start + 50)` named `junction{i}_start` and
  `[end - 50, end + 50)` named `junction{i}_end` (genomic left and right ends of the intron).
- **Search.** Windows are extracted from the human genome as plus-strand sequence
  (`bedtools getfasta -name`) and searched against each species:
  `blastn -evalue 1e-5 -outfmt 6 -max_target_seqs 1`. A second search per species writes pairwise
  alignments (`-outfmt 0`, default E-value) for inspection only.
- **Search sensitivity (as implemented, unchanged since 2025).** No `-task` is given, so BLAST+
  runs its default `megablast` task (28-nt word, reward/penalty 1/−2; the scoring is recorded at
  the end of `*_detailed_alignment.txt`), which is tuned for closely related sequences. A missing
  mouse hit therefore does not by itself show the absence of a homologous region.
  `-max_target_seqs 1` keeps the first qualifying subject found during the search, which is not
  guaranteed to be the best-scoring one. Both are reporting caveats ([S.12](no_ref_results_v37.md#4-documented-limitations-not-investigated-further)),
  not parameters to change silently.
- **Interpretation.** The plots show each tabular hit's E-value with reference lines at 1e-40
  (strong) and 1e-10 (moderate); no hit is filtered by them. Raw E-values are drawn on a logarithmic
  axis; a junction without any hit has no bar and is not listed on the x-axis. Donor and acceptor follow the MANE
  transcript strand of row `i`: on `+` the `start` window is the donor and `end` the acceptor; on
  `-` the reverse.

## 8. QC

`junctions/{mode}/strand_audit.tsv` reports, for `{mode}_default` and `{mode}_em`, each metric
with an explicit unit that is never mixed within a row: `records` (TieCov records),
`unique_junctions`, `mane_introns` (unique MANE intron coordinates) or `reads` (summed support).
Level `all_records` covers every TieCov record without threshold (XS-unknown records, junctions
split across XS states, junctions passing only after summing); `analysis_set` covers the
thresholded junctions (per orientation; MANE coordinate and minus-strand matches;
`xs_agrees_with_mane`). Metrics prefixed `legacy_` and `change_coordinate_matches` compare with
the pre-2026-11-03 matching logic and are not part of the analysis. Column semantics:
`scripts/strand_audit.py`.

`tests/check_real_run.py` checks a real run: one row per structural junction, every count
≥ `min_junction_reads` and equal to the sum of its TieCov records, and every MANE-intron junction
oriented by the MANE strand with the MANE motif.

## Output fields

- **`filtered_splice_pair_seqs.txt`** (one row per structural junction): `chrom`; `strand`,
  `donor`, `acceptor` in the motif orientation (`.` if unknown); `count` (summed support);
  `attribute` (`junction_id`, `junction_start`, `junction_end` = intron bounds); `motif_if_plus`,
  `motif_if_minus`; `xs_strand`, `xs_strands`; `orientation`.
- **`conserved_non_canonical.csv`** (tab-separated): `chrom`, `start`, `end` (intron bounds);
  `donor-acceptor`, `strand`, `transcript_id` (MANE); `count`; `xs_strand`, `xs_strands`,
  `xs_agrees_with_mane`.
- **`{chimp,mouse}_blast_results.tsv`**: BLAST tabular format 6 without header; `qseqid` is
  `junction{i}_{start|end}::chrom:from-to`.
