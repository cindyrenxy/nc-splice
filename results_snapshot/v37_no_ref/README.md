# Results snapshot: GENCODE v37, no-ref (annotation-independent alignment)

A small, tracked copy of the final outputs of the v37 no-ref run, so the reported numbers can be
checked without rerunning the workflow. Interpretation and the comparison with the 2025 report are
in [`docs/no_ref_results_v37.md`](../../docs/no_ref_results_v37.md); methods in
[`docs/methodology.md`](../../docs/methodology.md).

## Provenance

| Item | Value |
|---|---|
| Run | 2026-11-07, AWS EC2 `m6i.4xlarge` (us-east-2), 17 Geuvadis samples |
| Code | commit `c24ac61` (`logs/run_info.txt`); later code changes affect only the labels of the conservation plots (donor/acceptor `6965ccf`, N.5; y-axis, N.7 in DEVELOPMENT_PLAN) |
| Software | Docker image `sha256:12eb6446215daee251aa73383c6d01836ebb7481c656682b482b958e02b08174` |
| Config | `config/config.yaml` with `--config 'alignment_modes=[no_ref]'`; biological parameters unchanged (100 reads, ±50 bp, BLASTN E ≤ 1e-5) |
| Full archive | `s3://nc-splice/nc-splice/runs/v37_no_ref/` (private; adds BAMs and the complete logs) |
| Copied | 2026-11-21 from the local `results/v37/`, `figures/v37/`, `logs/v37/`, which were synced from that archive |

The files are byte-for-byte copies of the run outputs (paths relative to `results/v37/` are kept),
except:

- `figures/chimp_eval_no_ref.png`, `figures/mouse_eval_no_ref.png`: regenerated on 2026-11-29 from the
  unchanged tables in this directory, to correct the y-axis label (raw E-values on a logarithmic axis,
  previously labelled `log_2(E-value)`). No value changed. Earlier versions: the run's originals (S3
  archive; donor/acceptor labels swapped for minus-strand junctions) and the 2026-11-08 version made
  at `6965ccf` (this repository, commit `1eff629`). See [Regenerating the conservation
  figures](#regenerating-the-conservation-figures).
- `junctions/no_ref/edge_matching/filtered_splice_pair_seqs.txt.gz`: `gzip -n -9` of the run file
  (uncompressed MD5 `582f490284af71f682f6dbe692fa5410`).
- `logs/alignment_summary.tsv`: derived here from `config/samples.tsv` (column 5) and the HISAT2
  summaries in `logs/v37/align_no_ref_<sample>.log` (first line, "aligned concordantly 0 times",
  "overall alignment rate").

Only the edge-matching junction tables are included: the default-mode `filtered.out.junctions.bed`
and `filtered_splice_pair_seqs.txt` are identical (MD5 `dff7e1d188c6877d17f1b46601bc2a53` and
`582f490284af71f682f6dbe692fa5410` for both styles). The TieCov junction BED itself (30 MB) is not
included; it is in the S3 archive.

## Contents

| Path | Contents |
|---|---|
| `mane/splice_pair_analysis.csv` | MANE Select v37 introns per donor-acceptor pair |
| `junctions/no_ref/edge_matching/filtered_splice_pair_seqs.txt.gz` | All 101,875 junctions with ≥ 100 reads (summed over XS states): motif, orientation, XS |
| `junctions/no_ref/edge_matching/filtered_splice_pair_analysis.csv` | Read-weighted motif frequencies (junctions of known orientation) |
| `junctions/no_ref/edge_matching/filtered_splice_pair_selected.csv` | The same, restricted to pairs that occur in MANE |
| `junctions/no_ref/edge_matching/conserved_non_canonical.csv` | The 21 MANE-matched non-canonical junctions (row i = `junction{i}`) |
| `junctions/no_ref/strand_audit.tsv` | XS-strand and MANE-matching QC |
| `conservation/em_no_ref/` | ±50 bp flank BED/FASTA, BLASTN tabular results and pairwise alignments (chimpanzee, mouse) |
| `figures/` | The run's figures (`*_no_ref.png`, `GENCODE_V37.png`) |
| `logs/run_info.txt` | Commit, Docker image ID, instance type |
| `logs/check_real_run.txt` | Output invariant checks (`tests/check_real_run.py`), all passed |
| `logs/alignment_summary.tsv` | Per-sample read pairs and HISAT2 alignment rates |

The mouse figure draws only the 10 junctions with a BLASTN hit; junctions 4, 6, 7, 9, 12, 14, 15, 16,
18, 19 and 20 have no hit and do not appear on its x-axis.

## Regenerating the conservation figures

From the repository root, with the pinned image (no alignment or BLAST is rerun):

```bash
D=results_snapshot/v37_no_ref
docker run --rm -v "$PWD:/work" --user "$(id -u):$(id -g)" nc-splice:dev python3 scripts/plot_conservation.py \
    --chimp-tsv $D/conservation/em_no_ref/chimp_blast_results.tsv \
    --mouse-tsv $D/conservation/em_no_ref/mouse_blast_results.tsv \
    --junctions-csv $D/junctions/no_ref/edge_matching/conserved_non_canonical.csv \
    --chimp-out $D/figures/chimp_eval_no_ref.png --mouse-out $D/figures/mouse_eval_no_ref.png \
    --alignment-mode no_ref --strong-threshold 1e-40 --moderate-threshold 1e-10
```

Column definitions: [`docs/methodology.md`](../../docs/methodology.md#output-fields).

Verify the copy: `cd results_snapshot/v37_no_ref && md5sum -c MD5SUMS` (macOS: `md5 -r` and compare).
