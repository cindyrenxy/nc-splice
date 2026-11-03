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
if "${SMK[@]}" -n > /tmp/ncs_dry.log 2>&1 && grep -qE "^total +28$" /tmp/ncs_dry.log; then
    ok "dry-run DAG: 28 jobs"; else bad "dry-run"; tail -20 /tmp/ncs_dry.log; fi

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
if "${SMK[@]}" --forcerun sample_analysis > /tmp/ncs_force.log 2>&1; then ok "forcerun sample_analysis succeeded"; else bad "forcerun sample_analysis"; tail -20 /tmp/ncs_force.log; fi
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

interrupt_test() {  # interrupt_test <rule> <log file that appears when rule starts>
    local rule="$1" marker="$2"
    "${SMK[@]}" --forcerun "$rule" -n >/dev/null 2>&1
    rm -f "$marker"
    setsid "${SMK[@]}" --forcerun "$rule" > "/tmp/ncs_kill_${rule}.log" 2>&1 &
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
interrupt_test sample_analysis figures/synthetic/filtered_sample_heatmap_default.png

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

echo
echo "=== SUMMARY: ${pass} passed, ${fail} failed (work dir: ${WORK}) ==="
[[ $fail -eq 0 ]]
