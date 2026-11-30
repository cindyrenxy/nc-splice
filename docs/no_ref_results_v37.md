# v37 no-ref results (final) and comparison with the 2025 report

Status: **final** for the no-reference (genome-only HISAT2 index) branch, GENCODE v37. The numbers
apply to this mode and annotation only; ref mode and GENCODE v42 have no verified real-data results.
Recorded 2026-11-08. All numbers below were read from the files named next to them; nothing in
this document required new alignment, TieBrush, TieCov or BLAST runs.

Exact replacement text for the 2025 report is in [`report_errata_2025.md`](report_errata_2025.md).

## 1. Provenance

| Item | Value |
|---|---|
| Analysis run | 2026-11-07, AWS us-east-2, `m6i.4xlarge`; repo commit `c24ac61`; Docker image `sha256:12eb6446215daee251aa73383c6d01836ebb7481c656682b482b958e02b08174` (`logs/v37/run_info.txt`) |
| Tools | HISAT2 2.2.1, samtools 1.21, TieBrush/TieCov 0.0.7, BLAST+ 2.16.0 (`envs/nc-splice.yaml`, `Dockerfile`; BLAST version also in the `*_detailed_alignment.txt` headers) |
| Samples | 17 Geuvadis runs, ERR1880{23,25,28,30,31,33,34,35,36,37,40,42,44,57,60,66,78}, one per individual (`config/samples.tsv`) |
| References | GRCh38.p13 genome FASTA and GTF from GENCODE release 37; chimpanzee RefSeq GCF_028858775.2 (NHGRI_mPanTro3-v2.1_pri; file name `mPanTro3-v2.0.fa`); mouse GRCm39 from GENCODE release M27 |
| BLAST databases | chimp 26 sequences / 3,177,756,316 letters; mouse 61 sequences / 2,728,222,451 letters. Both equal the databases behind the 2025 results ([runbook §3.1](aws_no_ref_runbook.md#31-pilot-one-sample-err188060-the-smallest-run), reference regression check) |
| Parameters | unchanged: 100 reads, ±50 bp, BLASTN E ≤ 1e-5, 1e-40 / 1e-10 reference lines |
| Invariant checks | `tests/check_real_run.py --run v37 --mode no_ref --other-mode-absent`: all passed (`logs/v37/check_real_run.txt`) |
| Conservation figures | regenerated on 2026-11-08 at commit `6965ccf`, which only fixed the donor/acceptor labels, from the unchanged BLAST tables. Regenerated locally (matplotlib 3.10.8, not the pinned 3.9.2); junctions, E-values and bar heights were verified identical to the run's figures. The run's originals are in `figures/v37/superseded_pre_strand_fix/` and in S3. On 2026-11-29 the tracked figures (`results_snapshot/v37_no_ref/figures/`) were regenerated again from the same tables with the pinned environment (matplotlib 3.9.2): the axis label `log_2(E-value)` was wrong, since raw E-values are drawn on a base-10 logarithmic axis, and is now `E-value (log scale)` |
| Archive | `s3://nc-splice/nc-splice/runs/v37_no_ref/` (results, figures, logs, 17 sorted BAMs + merged edge-matching BAM); inputs under `raw/` and `refs/` (see the runbook status table) |

**2025 baseline.** Report `Project_Report_580_658_Ren.pdf` (dated 2025-11-30; the only version
found), code at commit `a3342bc` (2025-04-28), no-ref figures at `a8aa2bb`. The 2025 no-ref BLAST
tables were committed as empty files (`a8aa2bb:blastn/em_no_ref/*`, 0 bytes), so the 2025 no-ref
case-level values are known only from the report figures.

## 2. Results

| Quantity | Value | Source |
|---|---|---|
| MANE v37 introns | 160,894; GT-AG 99.090 %, GC-AG 0.763 %, AT-AC 0.109 %; 62 non-canonical introns (0.039 %) of 10 pair types; 13 pair types in total | `results/v37/mane/splice_pair_analysis.csv` |
| Junctions with ≥ 100 reads | 101,875 (orientation: 90,755 MANE strand, 10,727 XS, 393 unknown) | `junctions/no_ref/edge_matching/filtered_splice_pair_seqs.txt` |
| Read-weighted motif frequencies | GT-AG 99.162 %, GC-AG 0.667 %, AT-AC 0.056 %; most frequent non-canonical pair CT-TC 0.014 % (not a MANE pair), then AT-AT 0.012 %, GT-TG 0.010 %; all non-canonical pairs 0.116 % | `.../filtered_splice_pair_analysis.csv` |
| MANE non-canonical pair types seen in RNA-seq | 9 of 10; GG-AG not observed with an assigned strand (5 unknown-strand junctions, 986 reads, would read GG-AG on the minus strand) | `.../filtered_splice_pair_selected.csv`, `filtered_splice_pair_seqs.txt` |
| default vs edge-matching | `filtered.out.junctions.bed`, `filtered_splice_pair_seqs.txt` and `filtered_splice_pair_analysis.csv` are byte-identical; the merged BAMs differ (sample bedgraphs 123,887,881 vs 126,866,194 bytes) | `junctions/no_ref/{default,edge_matching}/` |
| MANE-matched non-canonical junctions | **21**: AT-AT 7, AT-AG 5, GT-AT 3, GT-GG 3, AT-AA 1, TT-AG 1, GT-TG 1; 13 on `+`, 8 on `-`; 143–4,458 reads | `junctions/no_ref/edge_matching/conserved_non_canonical.csv` |
| Chimpanzee | 42/42 flanks (21/21 junctions) hit; identity 97–100 %; E 2.7e-45 to 3.6e-39; 40/42 ≤ 1e-40; splice dinucleotide identical in all 42 alignments | `conservation/em_no_ref/chimp_*` |
| Mouse | 12/42 flanks from 10/21 junctions hit; identity 86–97 %; E 3.1e-34 to 1.9e-16 (none ≤ 1e-40, all ≤ 1e-10); both flanks only for junctions 3 and 11; splice dinucleotide identical in 10 of the 12 aligned flanks | `conservation/em_no_ref/mouse_*` |

Mouse detail (dinucleotides compared in the best BLAST alignment, genomic + strand):

- Junction 3, USP21 AT-AG: both flanks align and both dinucleotides are identical (AT…AG). The
  only junction whose full non-canonical pair is retained in mouse.
- Junction 11, KCMF1 AT-AT: both flanks align; the donor AT is retained, the acceptor reads AC in
  mouse, i.e. an AT-AC (U12-type canonical) intron in mouse.
- Junction 8, ACTR10 AT-AG: only the donor flank aligns, and mouse has GT (canonical donor).
- Junctions 1, 2, 5, 10, 13, 17, 21: one flank aligns, with an identical dinucleotide.

### MANE-matched non-canonical junctions

Intron coordinates are the TieCov junction-BED convention (0-based first intron base, exclusive
end). "In 2025 report" applies the 2025 matching rules to the per-record TieCov BED of this run
(per-record 100-read threshold, `.` read as minus, motif must equal MANE, minus-strand MANE bounds
2 bp inside the intron) and gives the count that rule would report, or the correction that now
admits the junction. Applying these rules reproduces exactly the 7 junctions and read counts of
the 2025 Fig. 4b. For junction 20 the deciding record is the 2,651-read `.` record (S.2/S.8); its
`+` and `-` records have one read each.

| # | Intron (chrom:start-end) | Strand | MANE pair | Gene (MANE transcript) | Reads | XS states | In 2025 report (reads) | Chimp E donor / acceptor | Mouse E donor / acceptor |
|---|---|---|---|---|---|---|---|---|---|
| 1 | chr1:37945850-37946251 | - | AT-AG | INPP5B (ENST00000373024.8) | 194 | . | no (S.1) | 1.3e-43 / 3.5e-44 | 8.8e-20 / – |
| 2 | chr1:63407126-63411145 | + | GT-AT | ALG6 (ENST00000263440.6) | 328 | +,. | no (S.2/S.8+S.9) | 2.7e-45 / 9.9e-40 | – / 3.1e-29 |
| 3 | chr1:161164612-161164834 | + | AT-AG | USP21 (ENST00000368002.8) | 571 | . | no (S.2/S.8) | 2.7e-45 / 2.7e-45 | 3.1e-34 / 2.4e-25 |
| 4 | chr10:95683195-95683521 | - | GT-GG | TCTN3 (ENST00000371217.10) | 1254 | . | no (S.1) | 2.7e-45 / 2.7e-45 | – / – |
| 5 | chr10:110596550-110598138 | + | AT-AT | SMC3 (ENST00000361804.5) | 1666 | . | yes (1666) | 1.3e-43 / 2.7e-45 | – / 8.7e-30 |
| 6 | chr12:110641627-110642248 | + | AT-AT | TCTN1 (ENST00000397659.9) | 167 | . | yes (167) | 1.3e-43 / 1.3e-43 | – / – |
| 7 | chr13:102872398-102873258 | + | AT-AT | ERCC5 (ENST00000652225.2) | 1417 | -,. | yes (1416) | 3.6e-39 / 1.3e-43 | – / – |
| 8 | chr14:58211399-58213630 | + | AT-AG | ACTR10 (ENST00000254286.9) | 1041 | +,. | no (S.2/S.8+S.9) | 2.7e-45 / 5.9e-42 | 1.9e-16 / – |
| 9 | chr18:23524174-23524428 | + | GT-GG | RMC1 (ENST00000269221.8) | 1215 | +,. | yes (565) | 2.7e-45 / 2.7e-45 | – / – |
| 10 | chr2:38582168-38583840 | - | AT-AT | HNRNPLL (ENST00000449105.8) | 484 | . | no (S.1) | 9.9e-45 / 2.7e-45 | 8.7e-25 / – |
| 11 | chr2:85043665-85046103 | + | AT-AT | KCMF1 (ENST00000409785.9) | 2828 | . | yes (2828) | 1.3e-43 / 1.3e-43 | 6.8e-21 / 1.9e-21 |
| 12 | chr2:169927405-169928726 | + | AT-AT | UBR3 (ENST00000272793.11) | 313 | . | yes (313) | 2.7e-45 / 2.7e-45 | – / – |
| 13 | chr22:19065067-19068099 | - | GT-AT | DGCR2 (ENST00000263196.12) | 296 | + | no (S.1) | 2.7e-45 / 2.7e-45 | 1.9e-16 / – |
| 14 | chr3:13378980-13379562 | - | AT-AG | NUP210 (ENST00000254508.7) | 1885 | -,. | no (S.1) | 5.9e-42 / 5.9e-42 | – / – |
| 15 | chr5:1078758-1079397 | - | GT-GG | SLC12A7 (ENST00000264930.10) | 143 | -,. | no (S.1) | 2.7e-45 / 5.9e-42 | – / – |
| 16 | chr5:80672858-80674982 | + | AT-AA | MSH3 (ENST00000265081.7) | 434 | . | no (S.2/S.8) | 2.7e-45 / 1.3e-43 | – / – |
| 17 | chr5:134816606-134817495 | + | TT-AG | DDX46 (ENST00000452510.7) | 1200 | . | no (S.2/S.8) | 2.7e-45 / 2.7e-45 | 4.1e-18 / – |
| 18 | chr5:140659834-140660114 | + | AT-AT | IK (ENST00000417647.7) | 4458 | . | yes (4458) | 1.3e-43 / 1.3e-43 | – / – |
| 19 | chr6:143432611-143433830 | - | GT-AT | ADAT2 (ENST00000237283.9) | 662 | + | no (S.1) | 1.3e-43 / 2.7e-45 | – / – |
| 20 | chr7:100887859-100888041 | + | GT-TG | SRRT (ENST00000611405.5) | 2653 | +,-,. | no (S.2/S.8+S.9) | 1.3e-43 / 1.3e-43 | – / – |
| 21 | chrX:120546616-120547135 | - | AT-AG | CUL4B (ENST00000371322.11) | 782 | -,. | no (S.1) | 2.7e-45 / 1.3e-43 | 1.1e-18 / – |

Junction numbers are the BLAST query numbers (`junction{i}` = row `i` of
`conserved_non_canonical.csv`) and the x-axis of
`results_snapshot/v37_no_ref/figures/{chimp,mouse}_eval_no_ref.png`. Those figures draw one bar per
BLASTN hit (lower is a better match). The mouse figure therefore shows only 10 junctions: 4, 6, 7, 9,
12, 14, 15, 16, 18, 19 and 20 have no hit and are not on its axis.

## 3. Comparison with the 2025 report (no-ref only)

| Report item | 2025 | Now | Classification | Reason |
|---|---|---|---|---|
| §3.1 / Fig. 1a, MANE v37 pair frequencies | 99.090 / 0.763 / 0.109 %, 10 non-canonical types | identical | consistent | same annotation and code path |
| §3.2 / Fig. 2c-d, motif frequencies | GT-AG > 99 %; GC-AG, AT-AC second and third | 99.16 / 0.67 / 0.056 % | consistent | — |
| §3.2 / Fig. 3c-d, MANE types in RNA-seq | 10 of 10 | 9 of 10 (no GG-AG) | expected difference | GG-AG came only from unknown-strand junctions read as minus (S.2); now unassigned (S.8) |
| §3.3 / Fig. 4b, "validated" (MANE-matched) junctions | 7 (6 AT-AT, 1 GT-GG) | 21 | expected difference (method correction, no new junctions: all 21 are annotated MANE introns) | S.1 admits the 8 minus-strand junctions; S.2/S.8 (and S.9) admit 6 plus-strand junctions whose reads carry no XS. The 2025 seven are all retained |
| §3.3, AT-AT most prevalent | 6 of 7 | 7 of 21 (still most frequent) | qualified | AT-AT is its own reverse complement, so it was the only pair that survived reading XS-less junctions as minus |
| §3.3, junction 9 (RMC1 GT-GG) reads | ~565 | 1215 | expected difference | S.9: the `+` (565) and XS-less (650) records are now summed |
| §3.3, annotation-bias inference (19 vs 7) | stated | unsupported | not comparable | the 7 was an undercount; the 19 ref-mode junctions were produced by the same 2025 logic (and contain one duplicate row, S.6) and were not recomputed |
| §3.4 / Fig. 5b, chimp | all conserved, near-perfect | 21/21, 97–100 % identity, dinucleotides identical | consistent observation; no inference about function (S.13) | the weakest 2025 hit (2025 junction 3, donor) is junction 7 here (E 3.6e-39) |
| §3.4 / Fig. 5d, mouse | 2 of 7 junctions hit; 1 with conserved dinucleotides | 10 of 21 hit, none ≤ 1e-40; full pair retained in 1 (USP21) | consistent observation, updated numbers; the 2025 conclusion of poor conservation in mouse is untested (S.12, S.13) | among the 2025 seven, SMC3 (one flank) and KCMF1 (both flanks) are the hits, as in 2025 |
| §4, default = edge-matching | identical, called surprising | byte-identical | consistent; explanation corrected | TieBrush `-E` changes how reads are grouped into merged records, not the number of reads spanning an intron, which is what TieCov reports |

No unexplained discrepancy remains for the no-ref branch.

## 4. Documented limitations (not investigated further)

Codes S.* are used in the code comments, tests and documents:

| Code | Topic | Status |
|---|---|---|
| S.1 | Minus-strand MANE intron bounds were 2 bp inside the intron | fixed 2026-11-03 |
| S.2 | Junctions with XS `.` were read as minus-strand | fixed 2026-11-03 |
| S.3 | Chimpanzee assembly: file name says `mPanTro3-v2.0`, data are GCF_028858775.2 (v2.1) | pinned by MD5 in `config/config.yaml`; file name kept |
| S.4 | HISAT2 `AS`/`YS` tags of some non-canonical spliced reads differ between `-p 1` and `-p > 1` | not used downstream; alignments are otherwise identical (`tests/run_synthetic_test.sh`, step 9) |
| S.5 | The ref index built by the workflow differs from the historical `hg38c_gencode.v37` | open (ref mode) |
| S.6 | The 2025 ref-mode set has 19 rows but 18 unique junctions | documented (errata) |
| S.7 | TieBrush `-E` groups reads by identical exon boundaries; the project calls this "edge-matching" | wording only |
| S.8 | Motif orientation of junctions without XS strand | fixed 2026-11-04 |
| S.9 | Read threshold was applied per TieCov XS record | fixed 2026-11-03 |
| S.10 | MANE matching by coordinates only, XS is QC | decided 2026-11-03 |
| S.11-S.14 | Limitations below | open |

- **XS/MANE strand disagreement (S.11).** Junctions 13 (DGCR2) and 19 (ADAT2) are GT-AT introns of
  minus-strand MANE genes whose reads carry XS `+`: on the plus strand the same bases read AT-AC,
  a canonical motif, which HISAT2 uses to set XS. Coordinates match MANE, so they are kept (S.10);
  their strand assignment rests on the annotation.
- **Unknown orientation.** 393 junctions (196,559 reads; 0.09 % of reads) have neither MANE
  coordinates nor an XS consensus and are excluded from motif frequencies, including 9 junctions
  that would read AT-AT on either strand.
- **Mouse dinucleotide check.** Based on a single BLAST alignment of each 100 bp flank only; no
  synteny or splice-site prediction in mouse.
- **BLAST sensitivity (S.12).** The searches use the BLAST+ default `megablast` task (28-nt word,
  reward/penalty 1/−2, as recorded in `*_detailed_alignment.txt`), designed for closely related
  sequences, and `-max_target_seqs 1`, which keeps the first qualifying subject rather than
  guaranteeing the best one. Mouse "no hit" calls therefore reflect search sensitivity as well as
  sequence divergence; half of each window is intronic. Identical in the 2025 analysis, so the
  comparison with 2025 is like for like.
- **No background control (S.13).** No reference set (for example flanks of canonical MANE
  introns) was searched with the same settings, so the chimpanzee/mouse contrast cannot be
  attributed to the non-canonical status of these junctions.
- **Pooled read support.** Counts are TieBrush-merged over the 17 samples; how many individuals
  support each junction was not computed.
- **Sample ERR188060 (S.14).** Overall alignment rate 88.60 % versus 94.87–98.01 % for the other
  16 samples (`logs/v37/align_no_ref_*.log`); not investigated.
- **2025 case-level mapping.** 2025 junction numbers are matched to the current ones assuming the
  2025 numbering also followed the sorted junction table; this is supported by the chimp and mouse
  bar patterns but cannot be checked against tables (the 2025 no-ref BLAST tables are empty files).
- **Scope of the conservation result.** The 21 junctions are MANE-matched with RNA-seq read support,
  not experimentally validated. Chimpanzee similarity is not evidence of functional importance, and
  missing mouse hits are not evidence that a site is not conserved (S.12, S.13).
- **Ref mode.** The with-annotation results in the report (Fig. 2a-b, 3a-b, 4a, 5a, 5c; 19
  junctions; 2 mouse junctions) come from the 2025 code and were not recomputed. They are affected
  by the same S.1/S.2/S.9 logic, and the HISAT2 index differs from the one the workflow builds (S.5).
- **Execution paths.** Verified with the Docker image and Snakemake. `--use-conda` has not been
  exercised, and `run_pipeline.sh` has been run on synthetic data only.
- **GENCODE v42.** The v42 MANE counts in the report (Fig. 1b) were not recomputed.
- **Data manifest.** `s3://nc-splice/nc-splice/manifests/data_manifest.tsv` covers the pilot inputs
  only; the MD5s of all 34 FASTQs are in `config/samples.tsv` and the S3 object metadata.

## 5. Remaining work (optional, outside the finalized no-ref stage)

- With-reference (ref) analysis: build the annotation-guided HISAT2 index (~200 GB RAM; the
  account's on-demand vCPU quota is 16, so a 256 GB instance needs Spot or a quota increase), or
  obtain the historical `hg38c_gencode.v37` index (S.5); then align, merge and analyse with the
  same corrected logic, reusing the archived FASTQs, references and MANE tables.
- S.11: inspect reads at junctions 13 and 19. S.14: examine the alignment rate of ERR188060.
- S.12 / S.13: a sensitivity search (`-task blastn` or `dc-megablast`, no `-max_target_seqs`) and a
  canonical-intron background set; both change the conservation analysis and need owner approval.
- GENCODE v42 run (`config/config.v42.yaml`).
- Revision of the 2025 report from [`report_errata_2025.md`](report_errata_2025.md), including the
  unchecked abstract.
- S3 housekeeping: noncurrent versions of the reference files (10.7 GB), one incomplete multipart
  upload, a lifecycle rule; refresh `data_manifest.tsv`.
- Upload the regenerated conservation figures to `s3://nc-splice/nc-splice/runs/v37_no_ref/figures/`
  if the archive should hold the corrected labels.
