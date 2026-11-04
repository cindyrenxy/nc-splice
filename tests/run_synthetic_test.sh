#!/usr/bin/env bash
# Synthetic integration test: runs the real Snakemake workflow on the synthetic
# dataset, checks outputs against ground truth, then exercises reruns,
# interruption recovery and determinism.
#
# Run inside the Docker image from the repo root:
#   docker run --rm -v "$PWD:/work" nc-splice:dev bash tests/run_synthetic_test.sh
#
# The repo is copied to an isolated work dir (default /tmp/ncsplice_synthetic) so
# real results/ and .snakemake/ metadata are never touched.
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
WORK="${1:-/tmp/ncsplice_synthetic}"
CFG="config/config.synthetic.yaml"
SMK=(snakemake --configfile "$CFG" --cores 4)
# Downstream analysis rules are generated per alignment mode x TieBrush style.
SA_RULES="sample_analysis_ref_default sample_analysis_ref_edge_matching sample_analysis_no_ref_default sample_analysis_no_ref_edge_matching"

pass=0; fail=0
ok()   { echo "  PASS  $*"; pass=$((pass + 1)); }
bad()  { echo "  FAIL  $*"; fail=$((fail + 1)); }
step() { echo; echo "=== $* ==="; }

# md5 of every deterministic text result (BAMs/PNGs excluded: embed headers/metadata)
fingerprint() {
    (cd "$WORK" && find results/synthetic -type f \
        \( -name '*.bed' -o -name '*.csv' -o -name '*.txt' -o -name '*.tsv' -o -name '*.fa' -o -name '*.gtf' \) \
        -not -path '*/indexes/*' -not -path '*/blast_db/*' -not -name 'bam_list.txt' \
        -not -name '*detailed_alignment.txt' -print0 | sort -z | xargs -0 md5sum)
}

step "Setup isolated work dir: $WORK"
rm -rf "$WORK"; mkdir -p "$WORK"
cp -r "$REPO"/{workflow,scripts,shell,config,envs,tests} "$WORK"/
rm -rf "$WORK/tests/synthetic/data"
cd "$WORK"

step "1. Synthetic data generation is deterministic"
python tests/synthetic/make_synthetic.py --outdir /tmp/ncsplice_gen_a >/dev/null 2>&1
python tests/synthetic/make_synthetic.py --outdir tests/synthetic/data >/dev/null 2>&1
if diff -r /tmp/ncsplice_gen_a tests/synthetic/data >/dev/null; then ok "two generations byte-identical"; else bad "generator not deterministic"; fi

step "2. Snakemake dry-run"
if "${SMK[@]}" -n > /tmp/ncs_dry.log 2>&1 && grep -qE "^total +37$" /tmp/ncs_dry.log; then
    ok "dry-run DAG: 37 jobs (both alignment modes)"; else bad "dry-run"; tail -20 /tmp/ncs_dry.log; fi

step "3. Full run + ground-truth checks"
if "${SMK[@]}" > /tmp/ncs_run1.log 2>&1; then ok "snakemake full run"; else bad "snakemake full run"; tail -30 /tmp/ncs_run1.log; fi
if python tests/synthetic/check_outputs.py > /tmp/ncs_check1.log 2>&1; then
    ok "check_outputs: $(tail -1 /tmp/ncs_check1.log)"; else bad "check_outputs"; cat /tmp/ncs_check1.log; fi
fingerprint > /tmp/ncs_fp1.txt
echo "  ($(wc -l < /tmp/ncs_fp1.txt) result files fingerprinted)"
ls results/synthetic/alignment/ref/*.sam >/dev/null 2>&1 && bad "temp() SAMs were not removed" || ok "temp() SAM files removed after sorting"

step "4. Idempotency: second invocation does nothing"
if "${SMK[@]}" -n 2>&1 | grep -q "Nothing to be done"; then ok "nothing to be done"; else bad "rerun would execute jobs"; fi

step "5. Forced rerun of sample_analysis (cache regression)"
# shellcheck disable=SC2086
if "${SMK[@]}" --forcerun $SA_RULES > /tmp/ncs_force.log 2>&1; then ok "forcerun sample_analysis succeeded"; else bad "forcerun sample_analysis"; tail -20 /tmp/ncs_force.log; fi
fingerprint > /tmp/ncs_fp2.txt
diff -q /tmp/ncs_fp1.txt /tmp/ncs_fp2.txt >/dev/null && ok "outputs identical after forced rerun" || { bad "outputs changed"; diff /tmp/ncs_fp1.txt /tmp/ncs_fp2.txt || true; }

step "6. Lost BAM is rebuilt before junctions are re-extracted"
rm results/synthetic/alignment/ref_sorted/SYN01.sorted.bam
# A missing intermediate alone is not rebuilt while downstream outputs are current
# (standard Snakemake behaviour; SAMs are temp() so this is the normal state).
"${SMK[@]}" -n 2>&1 | grep -q "Nothing to be done" && ok "missing intermediate alone: nothing rerun (outputs current)" \
    || bad "missing intermediate alone triggered reruns"
# Re-extracting junctions must first rebuild the lost BAM (requires BAMs to be
# declared inputs of extract_junctions; previously tiebrush got a missing file).
"${SMK[@]}" --forcerun extract_junctions -n > /tmp/ncs_plan.log 2>&1 || true
n_align=$(awk '$1=="align"{print $2; exit}' /tmp/ncs_plan.log)
[[ "$n_align" == "1" ]] && ok "forcerun extract_junctions re-aligns only the affected sample (align jobs: 1)" \
    || bad "align jobs planned: '$n_align'"
if "${SMK[@]}" --forcerun extract_junctions > /tmp/ncs_del.log 2>&1; then ok "recovery run succeeded"; else bad "recovery run"; tail -20 /tmp/ncs_del.log; fi
fingerprint > /tmp/ncs_fp3.txt
diff -q /tmp/ncs_fp1.txt /tmp/ncs_fp3.txt >/dev/null && ok "outputs identical after recovery" || { bad "outputs changed"; diff /tmp/ncs_fp1.txt /tmp/ncs_fp3.txt || true; }

interrupt_test() {  # interrupt_test "<rule ...>" <file the first rule writes while still running>
    local rules="$1" marker="$2"
    local rule="${rules%% *}"
    # shellcheck disable=SC2086
    "${SMK[@]}" --forcerun $rules -n >/dev/null 2>&1
    rm -f "$marker"
    # shellcheck disable=SC2086
    setsid "${SMK[@]}" --forcerun $rules > "/tmp/ncs_kill_${rule}.log" 2>&1 &
    local pid=$! waited=0
    while [[ ! -e "$marker" ]] && kill -0 "$pid" 2>/dev/null && (( waited < 600 )); do
        sleep 0.05; waited=$((waited + 1))
    done
    if [[ -e "$marker" ]] && kill -0 "$pid" 2>/dev/null; then
        kill -9 -- "-$pid" 2>/dev/null || true; wait "$pid" 2>/dev/null || true
        ok "killed snakemake (SIGKILL) while $rule was running"
    else
        wait "$pid" 2>/dev/null || true
        bad "could not interrupt during $rule (finished before kill)"; return
    fi
    "${SMK[@]}" --unlock >/dev/null 2>&1   # SIGKILL leaves the working-dir lock behind
    # Killed after the job wrote some of its outputs: Snakemake must refuse to treat
    # those partial outputs as complete unless told to rerun them.
    if "${SMK[@]}" -n > /tmp/ncs_inc.log 2>&1; then
        bad "partial outputs of killed $rule accepted without --rerun-incomplete"; tail -10 /tmp/ncs_inc.log
    else
        grep -q "IncompleteFilesException" /tmp/ncs_inc.log \
            && ok "partial outputs flagged: IncompleteFilesException ($(grep -c '^results\|^figures' /tmp/ncs_inc.log) files)" \
            || { bad "unexpected error after kill"; tail -10 /tmp/ncs_inc.log; }
    fi
    if "${SMK[@]}" --rerun-incomplete > "/tmp/ncs_resume_${rule}.log" 2>&1; then
        ok "--rerun-incomplete completed the workflow"; else bad "--rerun-incomplete"; tail -20 "/tmp/ncs_resume_${rule}.log"; fi
    fingerprint > /tmp/ncs_fp_k.txt
    diff -q /tmp/ncs_fp1.txt /tmp/ncs_fp_k.txt >/dev/null && ok "outputs identical after interruption + resume" \
        || { bad "outputs changed after resume"; diff /tmp/ncs_fp1.txt /tmp/ncs_fp_k.txt || true; }
}

# Kill points: the first output each job writes (job is still running afterwards).
step "7a. SIGKILL mid-mane_analysis (after first output), then --rerun-incomplete"
interrupt_test mane_analysis results/synthetic/mane/splice_coords.mane.bed
step "7b. SIGKILL mid-sample_analysis (after first figure), then --rerun-incomplete"
interrupt_test "$SA_RULES" figures/synthetic/filtered_sample_heatmap_default.png

step "8. Final ground-truth check after all reruns"
if python tests/synthetic/check_outputs.py > /tmp/ncs_check2.log 2>&1; then
    ok "check_outputs: $(tail -1 /tmp/ncs_check2.log)"; else bad "check_outputs"; cat /tmp/ncs_check2.log; fi

step "9. Thread-count independence (HISAT2 -p, hisat2-build -p)"
D=/tmp/ncs_threads; rm -rf "$D"; mkdir -p "$D"
G=tests/synthetic/data/genome.fa; FQ=tests/synthetic/data/fastq
hisat2-build -q -p 1 "$G" "$D/p1" && hisat2-build -q -p 2 "$G" "$D/p2"
same=1; for k in 1 2 3 4 5 6 7 8; do cmp -s "$D/p1.$k.ht2" "$D/p2.$k.ht2" || same=0; done
[[ $same == 1 ]] && ok "hisat2-build index identical with -p 1 and -p 2" || bad "hisat2-build output depends on -p"
# Records minus the AS/YS alignment-score tags (see characterisation below).
noscore() { grep -v '^@' | sed -E 's/\t(AS|YS):i:-?[0-9]+//g'; }
hisat2 -p 1 -x "$D/p1" -1 "$FQ/SYN01_1.fastq.gz" -2 "$FQ/SYN01_2.fastq.gz" 2>/dev/null > "$D/a0.sam"
hisat2 -p 2 --reorder -x "$D/p1" -1 "$FQ/SYN01_1.fastq.gz" -2 "$FQ/SYN01_2.fastq.gz" 2>/dev/null > "$D/a2.sam"
hisat2 -p 4 --reorder -x "$D/p1" -1 "$FQ/SYN01_1.fastq.gz" -2 "$FQ/SYN01_2.fastq.gz" 2>/dev/null > "$D/a4.sam"
cmp -s <(noscore < "$D/a0.sam") <(noscore < "$D/a2.sam") && cmp -s <(noscore < "$D/a0.sam") <(noscore < "$D/a4.sam") \
    && ok "hisat2 -p 2/4 --reorder: same records, order, positions, CIGAR, flags, MAPQ as single-thread default" \
    || bad "hisat2 alignments depend on -p"
n_as=$(diff <(grep -v '^@' "$D/a0.sam") <(grep -v '^@' "$D/a2.sam") | grep -c '^>' || true)
echo "  CHAR  hisat2 2.2.1 AS/YS score tags differ between -p 1 and -p >1 on ${n_as} records"
echo "        (non-canonical spliced reads: AS:i:0 single-threaded vs AS:i:-12 multi-threaded;"
echo "         not used by tiebrush/tiecov or any downstream step)"

step "9b. Junction reads split across XS states are summed (real tiebrush -E + tiecov)"
# Remove XS from every second ref-mode read: each junction becomes two TieCov
# records ('+'/'-' and '.') of ~70 reads, neither reaching 100 on its own.
D=/tmp/ncs_xssplit; rm -rf "$D"; mkdir -p "$D/em"
for s in SYN01 SYN02; do
    samtools view -h "results/synthetic/alignment/ref_sorted/$s.sorted.bam" \
        | awk -F'\t' -v OFS='\t' '/^@/ {print; next}
              {n++; if (n % 2 == 0) {o=$1; for (i=2; i<=NF; i++) if ($i !~ /^XS:A:/) o=o OFS $i; $0=o} print}' \
        | samtools view -b -o "$D/$s.bam" -
done
ls "$D"/SYN0?.bam > "$D/list.txt"
tiebrush -E -o "$D/merged.bam" "$D/list.txt" 2>/dev/null
tiecov -j "$D/em/filtered.out.junctions.bed" "$D/merged.bam" 2>/dev/null
if python tests/synthetic/check_xs_split.py "$D" > /tmp/ncs_xssplit.log 2>&1; then
    ok "$(tail -1 /tmp/ncs_xssplit.log)"; else bad "xs-split aggregation"; cat /tmp/ncs_xssplit.log; fi

step "10. Data-preparation stage through Snakemake (file:// 'remote', no network)"
# Same synthetic data, but obtained via the production download rules: manifest
# with per-mate URL + MD5, gzipped references with MD5, verify_fastq_md5 gating align.
REMOTE=/tmp/ncs_remote; rm -rf "$REMOTE"; mkdir -p "$REMOTE"
cp tests/synthetic/data/fastq/*.fastq.gz "$REMOTE"/
for f in genome.fa annotation.gtf chimp.fa mouse.fa; do gzip -n -c "tests/synthetic/data/$f" > "$REMOTE/$f.gz"; done
python3 - "$REMOTE" <<'PY'
import hashlib, os, sys
r = sys.argv[1]
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
cols = ["sample", "run_accession", "sample_alias", "library_layout", "read_pairs", "bases",
        "fastq_1_url", "fastq_1_md5", "fastq_1_bytes", "fastq_2_url", "fastq_2_md5", "fastq_2_bytes"]
with open("config/samples.synthetic_remote.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for s in ("1", "2"):
        f1, f2 = (f"{r}/SYN0{s}_{m}.fastq.gz" for m in (1, 2))
        fh.write("\t".join([s, f"SYN0{s}", "synthetic", "PAIRED", "0", "0",
                            "file://" + f1, md5(f1), str(os.path.getsize(f1)),
                            "file://" + f2, md5(f2), str(os.path.getsize(f2))]) + "\n")
cfg = open("config/config.synthetic.yaml").read()
cfg = cfg.replace('run_name: "synthetic"', 'run_name: "synthetic_dl"')
for key, name in [("genome_fasta", "genome.fa"), ("annotation_gtf", "annotation.gtf"),
                  ("chimp_fasta", "chimp.fa"), ("mouse_fasta", "mouse.fa")]:
    cfg = cfg.replace(f'"tests/synthetic/data/{name}"', f'"results/synthetic_dl/refs/{name}"')
cfg = cfg.replace('fastq_dir:    "tests/synthetic/data/fastq"', 'fastq_dir:    "results/synthetic_dl/fastq"')
cfg = cfg.replace("results/synthetic/indexes", "results/synthetic_dl/indexes").replace(
    "results/synthetic/blast_db", "results/synthetic_dl/blast_db")
cfg += '\nsample_manifest: "config/samples.synthetic_remote.tsv"\n'
for key, name in [("genome", "genome.fa"), ("annotation", "annotation.gtf"),
                  ("chimp", "chimp.fa"), ("mouse", "mouse.fa")]:
    cfg += f'{key}_url: "file://{r}/{name}.gz"\n{key}_md5: "{md5(f"{r}/{name}.gz")}"\n'
open("config/config.synthetic_dl.yaml", "w").write(cfg)
PY
DL=(snakemake --configfile config/config.synthetic_dl.yaml --cores 4)
# Pre-seed a truncated partial download: must be resumed, not trusted.
mkdir -p results/synthetic_dl/fastq
head -c 4000 "$REMOTE/SYN01_1.fastq.gz" > results/synthetic_dl/fastq/SYN01_1.fastq.gz.part
"${DL[@]}" -n download > /tmp/ncs_dlplan.log 2>&1 || true
n_dl=$(awk '$1=="download_fastq"{print $2; exit}' /tmp/ncs_dlplan.log)
n_ref=$(grep -cE '^download_(genome|annotation|chimp|mouse) ' /tmp/ncs_dlplan.log || true)
[[ "$n_dl" == "4" && "$n_ref" -ge 4 ]] && ok "download target plans 4 FASTQ + 4 reference downloads" \
    || bad "download plan: fastq='$n_dl' refs='$n_ref'"
if "${DL[@]}" download > /tmp/ncs_dl.log 2>&1; then ok "snakemake download completed"; else bad "snakemake download"; tail -20 /tmp/ncs_dl.log; fi
grep -q "resuming" logs/synthetic_dl/download_fastq_1_1.log && ok "pre-existing .part was resumed" || bad "partial file not resumed"
cmp -s results/synthetic_dl/fastq/SYN01_1.fastq.gz "$REMOTE/SYN01_1.fastq.gz" && ok "resumed FASTQ byte-identical to source" || bad "resumed FASTQ differs"
ls results/synthetic_dl/qc/fastq_md5/*.ok 2>/dev/null | wc -l | grep -q '^ *4$' && ok "4 FASTQ MD5 verification markers written" || bad "md5 markers missing"
if "${DL[@]}" > /tmp/ncs_dlrun.log 2>&1; then ok "full analysis on downloaded data completed"; else bad "analysis after download"; tail -20 /tmp/ncs_dlrun.log; fi
cmp -s <(cd results/synthetic_dl && find junctions mane conservation -type f \( -name '*.bed' -o -name '*.csv' -o -name '*.txt' -o -name '*.tsv' \) -not -name '*detailed*' -not -name 'mane.gtf' -print0 | sort -z | xargs -0 md5sum) \
       <(cd results/synthetic && find junctions mane conservation -type f \( -name '*.bed' -o -name '*.csv' -o -name '*.txt' -o -name '*.tsv' \) -not -name '*detailed*' -not -name 'mane.gtf' -print0 | sort -z | xargs -0 md5sum) \
    && ok "results from downloaded inputs identical to direct-input run" || bad "download-path results differ"
# Corrupted remote file: verification must fail and leave no FASTQ behind.
rm -f results/synthetic_dl/fastq/SYN02_2.fastq.gz results/synthetic_dl/qc/fastq_md5/SYN02_2.ok
printf 'corrupted' >> "$REMOTE/SYN02_2.fastq.gz"
if "${DL[@]}" download > /tmp/ncs_dlbad.log 2>&1; then bad "corrupted download was accepted"
else
    grep -q "MISMATCH" logs/synthetic_dl/download_fastq_2_2.log && [[ ! -e results/synthetic_dl/fastq/SYN02_2.fastq.gz ]] \
        && ok "corrupted remote: MD5 mismatch, job failed, no FASTQ left behind" || bad "corruption handling"
fi

step "11. No-ref-only run (alignment_modes=[no_ref]) in a separate run_name"
# Exactly the command-line override used for the real no-ref analysis. Separate
# run_name, index and BLAST DB dirs: nothing from the dual-mode run is reused.
NR=(snakemake --configfile "$CFG" --cores 4 --config run_name=synthetic_noref "alignment_modes=[no_ref]"
    no_ref_index_dir=results/synthetic_noref/indexes/hisat2_no_ref blast_db_dir=results/synthetic_noref/blast_db)
"${NR[@]}" -n > /tmp/ncs_nr_dry.log 2>&1 || true
jobs_of() { awk -v r="$1" '$1==r {print $2; exit}' "$2"; }
if grep -qE "^total +21$" /tmp/ncs_nr_dry.log && [[ -z "$(jobs_of build_index_ref /tmp/ncs_nr_dry.log)" ]] \
        && [[ "$(jobs_of align /tmp/ncs_nr_dry.log)" == "2" ]] \
        && ! grep -qE "^(sample_analysis_ref_|mane_non_canonical_ref|mane_validated_ref|plot_conservation_ref)" /tmp/ncs_nr_dry.log \
        && ! grep -qE "alignment/ref|junctions/ref/|conservation/em/|hisat2_index_ref" /tmp/ncs_nr_dry.log; then
    ok "no-ref DAG: 21 jobs, no build_index_ref, align 2 (no_ref only), no ref rule or path"
else bad "no-ref DAG"; sed -n '/^Job stats/,/^total/p' /tmp/ncs_nr_dry.log; fi
if "${NR[@]}" > /tmp/ncs_nr_run.log 2>&1; then ok "no-ref-only run completed"; else bad "no-ref-only run"; tail -30 /tmp/ncs_nr_run.log; fi
if python tests/synthetic/check_outputs.py --modes no_ref --results results/synthetic_noref \
        --figures figures/synthetic_noref --logs logs/synthetic_noref > /tmp/ncs_nr_check.log 2>&1; then
    ok "check_outputs --modes no_ref: $(tail -1 /tmp/ncs_nr_check.log)"; else bad "check_outputs no_ref"; cat /tmp/ncs_nr_check.log; fi
if python tests/check_real_run.py --run synthetic_noref --mode no_ref --other-mode-absent > /tmp/ncs_nr_real.log 2>&1; then
    ok "check_real_run.py (real-data invariants) on the no-ref run"; else bad "check_real_run.py"; cat /tmp/ncs_nr_real.log; fi
# No-ref outputs must not depend on whether ref ran: compare with the dual-mode run.
nr_fp() { (cd "results/$1" && find mane junctions/no_ref conservation/em_no_ref -type f \
            \( -name '*.bed' -o -name '*.csv' -o -name '*.txt' -o -name '*.tsv' -o -name '*.fa' -o -name '*.gtf' \) \
            -not -name '*detailed_alignment.txt' -print0 | sort -z | xargs -0 md5sum); }
cmp -s <(nr_fp synthetic) <(nr_fp synthetic_noref) && [[ $(nr_fp synthetic | wc -l) -ge 20 ]] \
    && ok "no-ref tables/BEDs/BLAST byte-identical to the dual-mode run ($(nr_fp synthetic | wc -l) files)" \
    || { bad "no-ref outputs differ from dual-mode run"; diff <(nr_fp synthetic) <(nr_fp synthetic_noref) || true; }
same_png=1
for f in filtered_sample_heatmap_default filtered_sample_heatmap_em filtered_sample_analysis_default \
         filtered_sample_analysis_em non_canonical_distribution conserved_non_canonical_distribution chimp_eval mouse_eval; do
    cmp -s "figures/synthetic/${f}_no_ref.png" "figures/synthetic_noref/${f}_no_ref.png" || same_png=0
done
[[ $same_png == 1 ]] && ok "no-ref figures byte-identical to the dual-mode run" || bad "no-ref figures differ"
same_bam=1
for s in SYN01 SYN02; do
    cmp -s <(samtools view "results/synthetic/alignment/no_ref_sorted/$s.sorted.bam") \
           <(samtools view "results/synthetic_noref/alignment/no_ref_sorted/$s.sorted.bam") || same_bam=0
done
[[ $same_bam == 1 ]] && ok "no-ref BAM records identical to the dual-mode run" || bad "no-ref BAMs differ"
# Adding ref later (default alignment_modes, same run_name) must only add ref jobs.
NR_BOTH=(snakemake --configfile "$CFG" --cores 4 --config run_name=synthetic_noref
         no_ref_index_dir=results/synthetic_noref/indexes/hisat2_no_ref blast_db_dir=results/synthetic_noref/blast_db)
"${NR_BOTH[@]}" -n > /tmp/ncs_nr_add.log 2>&1 || true
if [[ "$(jobs_of build_index_ref /tmp/ncs_nr_add.log)" == "1" ]] && ! grep -qE "^[a-z_]*no_ref[a-z_]* " /tmp/ncs_nr_add.log \
        && ! grep -qE "^(build_index_no_ref|build_blast_db|prepare_mane|mane_analysis) " /tmp/ncs_nr_add.log \
        && [[ "$(jobs_of align /tmp/ncs_nr_add.log)" == "2" && "$(jobs_of sort_bam /tmp/ncs_nr_add.log)" == "2" ]] \
        && [[ "$(jobs_of extract_junctions /tmp/ncs_nr_add.log)" == "2" ]]; then
    ok "adding ref later plans only ref jobs (no_ref outputs, MANE, indexes, BLAST DBs reused)"
else bad "adding ref re-plans no_ref/shared jobs"; sed -n '/^Job stats/,/^total/p' /tmp/ncs_nr_add.log; fi

echo
echo "=== SUMMARY: ${pass} passed, ${fail} failed (work dir: ${WORK}) ==="
[[ $fail -eq 0 ]]
