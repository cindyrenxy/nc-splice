# Errata and revision text for the 2025 report

Report: *Detecting Non-Canonical Splicing Events in RNA-Seq Data*, Cindy Ren, dated
November 30, 2025 (`Project_Report_580_658_Ren.pdf`, kept unchanged outside this repository).

This file lists the minimum changes needed so the report agrees with the finalized v37 no-ref
results. Every number is taken from the files cited in
[`no_ref_results_v37.md`](no_ref_results_v37.md), which also explains each difference. Quoted
"Original" text is from the PDF (line breaks and hyphenation removed).

Scope: only the GENCODE v37 no-reference (genome-only index) results have been verified with real
data under the corrected workflow. The with-annotation results (Fig. 2a-b, 3a-b, 4a, 5a, 5c) and the
v42 counts (Fig. 1b) were not recomputed; item E1 gives the caveat to attach to the former. The
original report is kept unchanged; this file revises it and does not replace it.

Terminology: the 2025 text calls a junction "validated" when it matches a MANE intron and has read
support. That is an annotation match with RNA-seq read support, not experimental validation, so the
replacement text says "MANE-matched with RNA-seq read support". "Original" quotes keep the 2025 wording.

## Status of the 2025 conclusions

**Observations that current evidence supports (v37 no-ref)**

| Observation | Evidence |
|---|---|
| GT-AG, GC-AG and AT-AC make up almost all junction reads | 99.16 %, 0.67 % and 0.056 % |
| Some non-canonical MANE introns have RNA-seq read support | 21 MANE-matched junctions with ≥ 100 reads; the seven of 2025 are among them |
| Flanks of all 21 have near-identical BLASTN matches in chimpanzee | 42/42 flanks, 97-100 % identity, splice dinucleotides identical in all 42 |
| Fewer flanks have a BLASTN match in mouse under the settings used | 12/42 flanks, 10/21 junctions, E ≥ 3.1e-34; dinucleotides identical in 10 of the 12 |
| Default and edge-matching modes give identical junctions | byte-identical junction tables |

**Conclusions that need correction**

| 2025 statement | Correction |
|---|---|
| 7 validated junctions without annotation | 21 MANE-matched junctions with RNA-seq read support. See the note below |
| AT-AT is the most prevalent pair (6 of 7) | still the most frequent, but 7 of 21 |
| All 10 MANE non-canonical pair types found in RNA-seq | 9 of 10 (no-ref) |
| 19 vs 7 suggests a bias introduced by the annotation | not supported: the 7 was an undercount and the 19 were not recomputed |
| Identical default/edge-matching results are surprising | expected from what TieCov counts (D1) |
| 18 samples (§2.1, §3.2) | 17 runs; the accession list contains 17 |

*7 → 21.* The change is a correction of the method applied to introns that were already annotated in
MANE Select: coordinate matching of minus-strand introns (S.1, 8 junctions), and the handling of
reads without a strand tag together with summing read support over strand records (S.2/S.8, S.9,
6 plus-strand junctions). Applying the 2025 rules to the junction file of the current run gives
exactly seven junctions (6 AT-AT, 1 GT-GG), with the read counts shown in 2025 Fig. 4b. The other 14 are not newly discovered
or unannotated junctions.

**Interpretations that have not been tested**

| Interpretation | Why it remains open |
|---|---|
| Non-canonical splice sites are poorly conserved in mouse (2025 §3.4) | S.12: the searches ran as `megablast` (28-nt word), tuned for closely related sequences, with `-max_target_seqs 1`; a missing hit does not show that the site is absent or not conserved. Half of each window is intronic, and no synteny or mouse splice-site analysis was done |
| Non-canonical status explains the chimpanzee/mouse contrast | S.13: no control set (e.g. canonical MANE introns) was searched with the same settings |
| Chimpanzee similarity indicates functional importance | human and chimpanzee genomes are highly similar overall, so similarity of 100 bp windows alone, without a control, is not evidence of functional importance |

**Not checked: the abstract.** The PDF is an online-only OneDrive file and could not be read when
this section was written (2026-11-29). The project notes say that the abstract also gives 18
samples; this is unconfirmed. Before revising the report, check the abstract for the sample count
and for the conclusions listed above.

## A. Methods

**A1. §2.1, genome source.**
Original: "The human reference genome assembly GRCh38.p13 was downloaded from the NCBI Genome
Reference Consortium [7]."
Replace with: "The human reference genome assembly GRCh38.p13 [7] was obtained from GENCODE
Release 37 (genome FASTA including the reference chromosomes, scaffolds, assembly patches and
haplotypes)."

**A2. §2.1, read format and sample count.**
Original: "Paired-end RNA-sequencing data (FASTA format) were obtained from the Geuvadis consortium
(ENA project ID: PRJEB3366) [5]. For this study, 18 individuals were selected from the 462
available in the Geuvadis project, including ERR188023, …"
Replace with: "Paired-end RNA-sequencing data (FASTQ format) were obtained from the Geuvadis
consortium (ENA project ID: PRJEB3366) [5]. For this study, 17 individuals were selected from the
462 available in the Geuvadis project, one sequencing run each: ERR188023, …"
(The accession list itself is correct and contains 17 runs.)

**A3. §2.1, chimpanzee and mouse genomes.**
Original: "The chimpanzee reference genome was obtained from NCBI (GenBank accession
GCA_028858775.3; RefSeq accession GCF_028858775.2) [8]. The mouse reference genome was obtained
from NCBI (GenBank accession GCA_000001635.9; RefSeq accession GCF_000001635.27) [9]."
Replace with: "The chimpanzee reference genome was obtained from NCBI RefSeq (GCF_028858775.2,
NHGRI_mPanTro3-v2.1_pri) [8]; the GenBank version of this assembly (GCA_028858775.3) is not
identical and was not used. The mouse reference genome assembly GRCm39 (GCA_000001635.9;
GCF_000001635.27) [9] was obtained from GENCODE Release M27."

**A4. §2.3, junction extraction and read threshold.**
Original: "Splice junctions were extracted using Tiebrush [12] in either default mode or
edge-matching mode. To reduce transcriptional and alignment noise, splice junctions supported by
fewer than 100 read occurrences were filtered out. A custom Python script was developed to extract
the splice donor and acceptor dinucleotide sequences based on the human reference genome."
Replace with: "The merged alignments were generated by Tiebrush [12] either in default mode or in
edge-matching mode (option -E), restricted to MANE Select gene regions, and splice junctions were
extracted with Tiecov [12]. Tiecov reports a junction separately for each strand tag (XS) carried
by its reads; the read counts of these records were summed for each intron. To reduce
transcriptional and alignment noise, splice junctions supported by fewer than 100 reads across all
samples were filtered out. A custom Python script was developed to extract the splice donor and
acceptor dinucleotide sequences based on the human reference genome. Junctions at MANE intron
coordinates were read on the strand of the MANE transcript, other junctions on the strand given by
the XS tag; junctions without either (393 of 101,875 in the alignment without annotation) were not
assigned a dinucleotide pair."

**A5. §2.4, MANE matching and BLAST.**
Original: "A custom Python script was used to identify splice junctions that shared the same
intronic coordinates between those annotated in the MANE Select set and those detected by Tiecov
in Geuvadis RNA-seq samples. For each identified junction, a 100 bp sequence window surrounding
the donor and acceptor sites (±50 bp into the adjacent exons) was extracted. These sequences were
then queried against the chimpanzee and mouse genomes using BLASTN [13] to assess conservation."
Replace with: "A custom Python script was used to identify splice junctions that shared the same
intronic coordinates between those annotated in the MANE Select set (on either strand) and those
detected by Tiecov in Geuvadis RNA-seq samples; the donor-acceptor pair of a matched junction is
that of the MANE transcript. For each identified junction, a 100 bp sequence window surrounding the
donor and acceptor sites (50 bp into the adjacent exon and 50 bp into the intron) was extracted.
These sequences were then queried against the chimpanzee and mouse genomes using BLASTN [13]
(version 2.16.0, default megablast task, -max_target_seqs 1, E-value ≤ 1e-5) to assess sequence
similarity."

## B. Results

**B1. §3.1, number of pair types (clarification).**
Original: "A total of 10 and 11 distinct donor-acceptor pairs, defined as unique dinucleotide
combinations, were identified from the MANE annotations in GENCODE v37 (Fig. 1a) and v42
(Fig. 1b), respectively."
Replace with: "A total of 10 and 11 distinct non-canonical donor-acceptor pairs, defined as unique
dinucleotide combinations, were identified from the MANE annotations in GENCODE v37 (Fig. 1a) and
v42 (Fig. 1b), respectively."
(v37: 62 of 160,894 MANE introns, 0.039 %; the v42 count was not recomputed.)

**B2. §3.2, sample count.**
Original: "… in real RNA-sequencing data from 18 samples in the Geuvadis consortium …"
Replace "18 samples" with "17 samples".

**B3. §3.2, alignment guidance and the two Tiebrush modes.**
Original: "To minimize alignment bias toward canonical splicing sites, HISAT2 alignments were
performed both with (Fig. 2a, 2b) and without (Fig. 2c, 2d) guidance from the MANE annotation.
Junctions were identified using TieBrush and TieCov [12]. To maximize the detection of novel
splicing events, two alignment modes - default mode and edge-matching mode - which differ in their
sensitivity to splice junctions, were utilized and compared."
Replace with: "To minimize alignment bias toward canonical splicing sites, HISAT2 alignments were
performed both with (Fig. 2a, 2b) and without (Fig. 2c, 2d) guidance from the GENCODE v37
annotation. Junctions were identified using TieBrush and TieCov [12]. Two TieBrush merging modes,
default mode and edge-matching mode, were utilized and compared."

**B4. §3.2, canonical frequencies (no-ref values).** After "… accounting for more than 99% of all
junctions." add: "In the alignment without annotation, GT-AG, GC-AG and AT-AC accounted for
99.16%, 0.67% and 0.056% of junction reads, respectively."

**B5. §3.2, MANE pair types in RNA-seq (method description and 10 → 9).**
Original: "To accomplish this, donor and acceptor dinucleotide sequences corresponding to the
genomic coordinates of MANE-annotated splice sites from GENCODE v37 were extracted, and their
distribution was visualized in a histogram. All 10 distinct donor-acceptor dinucleotide pairs
identified in the MANE annotation were also detected in the RNA-seq dataset, confirming that
non-canonical splicing events occur in real biological samples (Fig. 3)."
Replace with: "To accomplish this, junctions whose donor-acceptor dinucleotide pair also occurs
among the MANE-annotated splice sites from GENCODE v37 were selected, and their distribution was
visualized in a histogram. In the alignment without annotation, 9 of the 10 non-canonical
donor-acceptor pairs identified in the MANE annotation were also observed among the RNA-seq
junctions (Fig. 3c, 3d). This compares pair types only; a pair observed at unannotated coordinates
may also reflect alignment artifacts. The remaining pair, GG-AG, appeared only at five
junctions (986 reads) whose strand could not be determined; these would read GG-AG only if transcribed from the minus strand."

**B6. §3.3, MANE-matched junctions, AT-AT, and the annotation-bias sentence.**
Original: "Using a customized Python script, I identified 19 and 7 validated non-canonical splice
sites from Geuvadis alignments performed with and without annotation, respectively (Fig. 4a, 4b).
In both alignment modes, AT-AT was the most prevalent non-canonical donor-acceptor dinucleotide
combination. These results suggest that alignment with a reference annotation may introduce a bias
toward known annotated splice junctions."
Replace with: "Using a customized Python script, I identified 21 MANE-matched non-canonical splice
junctions with RNA-seq read support in Geuvadis alignments performed without annotation (Fig. 4b):
7 AT-AT, 5 AT-AG, 3 GT-AT, 3 GT-GG, and one each of AT-AA, TT-AG and GT-TG, located in 21 genes on both strands (13 on the
plus strand, 8 on the minus strand) and supported by 143 to 4,458 reads. AT-AT was the most
prevalent non-canonical donor-acceptor dinucleotide combination, but not a dominant one."
Delete the sentence on annotation bias. If the count of 7 is mentioned, state that the difference
comes from corrected matching, strand handling and read aggregation (see "7 → 21" above). If the
with-annotation result is kept, see E1.

**B7. §3.4, conservation results.**
Original: "In both the reference annotation-guided and no-reference guided alignments, all
validated splice sites were conserved in chimpanzee with near-perfect matches (Fig. 5a, 5b)."
Replace with: "All 21 MANE-matched junctions from the alignment without annotation had
near-perfect matches in chimpanzee (Fig. 5b): both 100 bp windows of every junction matched
the chimpanzee genome with 97–100% identity (E-values 2.7e-45 to 3.6e-39; 40 of 42 below 1e-40),
and the donor and acceptor dinucleotides were identical in all 42 alignments. Because human and
chimpanzee genomes are highly similar overall and no control set was searched, this similarity alone
does not indicate functional importance."

Original: "When the validated splice sites were queried against the mouse genome, poor
conservation was observed. Taken together, this analysis suggests that non-canonical splice sites
show poor conservation across evolutionary distances. However, the validated splice sites were
poorly conserved in mouse (Fig. 5c, 5d), indicated by missing match results in the BLASTN results
and on average higher e-value. Only 2 and 1 splice junctions from alignments with or without
reference annotation showed conserved non-canonical donor-acceptor dinucleotides."
Replace with: "Fewer windows matched the mouse genome (Fig. 5d): 12 of the 42 windows, from 10 of
the 21 junctions, had a BLASTN match (86–97% identity; best E-value 3.1e-34), and two junctions
matched on both sides. The splice dinucleotide was identical in 10 of the 12 aligned windows. One splice
junction, an AT-AG intron of USP21 (chr1:161,164,612–161,164,834), retained its complete
non-canonical donor-acceptor dinucleotide pair in mouse; at the other junction matched on both
sides (KCMF1, AT-AT), the mouse sequence reads AT-AC, a canonical pair. The searches used
megablast, which is designed for closely related sequences, so the absence of a match does not show
that a splice site is not conserved in mouse; and without a canonical-intron control, the difference
between the two species cannot be attributed to the non-canonical status of these junctions."
(The original sentence order repeated the mouse result twice; the replacement merges it and removes
the general conclusion "non-canonical splice sites show poor conservation across evolutionary
distances", which has not been tested.)

## C. Figures

| Figure | Change | File (`results_snapshot/v37_no_ref/figures/`) |
|---|---|---|
| 2c, 2d | replace (values above) | `filtered_sample_heatmap_default_no_ref.png`, `filtered_sample_heatmap_em_no_ref.png` |
| 3c, 3d | replace (9 MANE non-canonical types) | `filtered_sample_analysis_default_no_ref.png`, `filtered_sample_analysis_em_no_ref.png` |
| 4b | replace (21 junctions, 7 pair types) | `conserved_non_canonical_distribution_no_ref.png` |
| 5b, 5d | replace (21 junctions; donor/acceptor labelled by transcript strand; axis label corrected to "E-value (log scale)") | `chimp_eval_no_ref.png`, `mouse_eval_no_ref.png` |
| 1a | unchanged (identical values) | `GENCODE_V37.png` |

Suggested addition to the Figure 5 caption: "Junction numbers follow the table of
MANE-matched junctions (chromosome order); donor and acceptor follow the transcript strand. Lower
bars are better matches. The mouse panel shows only the 10 junctions with at least one BLASTN match;
the other 11 (4, 6, 7, 9, 12, 14, 15, 16, 18, 19, 20) have no match and are not drawn." The table is in
`docs/no_ref_results_v37.md` §2 and can be added as a supplementary table.

## D. Discussion

**D1. Default vs edge-matching.**
Original: "One surprising finding was that the Tiecov default mode and edge-matching mode produced
identical junction coordinates in the output (Fig. 2a, 2b). Given the intention behind the
edge-matching mode, I would have expected greater differences between the junctions identified by
the default and edge-matching modes, particularly when a large-scale RNA-seq dataset is provided."
Replace with: "The Tiebrush default mode and edge-matching mode produced identical junctions and
read counts (Fig. 2). This is expected: edge-matching changes how reads are grouped into merged
alignment records, not the number of reads spanning each intron, which is what Tiecov reports.
The two modes differ in the merged alignments (and coverage), but not at the junction level."

**D2. MANE vs Geuvadis pair types (supporting detail, optional).** After "… were not the most
frequently observed non-canonical splice pair types in the Geuvadis samples." add: "(in the
alignment without annotation the most frequent non-canonical pair was CT-TC, which does not occur
in MANE Select)."

## E. With-annotation results (not recomputed)

**E1.** If Fig. 2a-b, 3a-b, 4a, 5a, 5c and the numbers 19 ("validated" junctions) and 2 (mouse) are
kept, add to §3.3: "Results from the alignment with annotation were obtained with an earlier
version of the analysis that did not match minus-strand junctions or junctions without a strand
tag, and they have not been updated; they are shown for reference only." The 19 rows also contain
one duplicated junction (chr5:140,659,834–140,660,114), i.e. 18 unique junctions. Removing these
panels is the cleaner alternative.
