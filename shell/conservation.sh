#!/usr/bin/env bash
# Build BLAST databases for chimp and mouse, then run BLASTN on conserved junction
# flanking sequences. Processes both em and em_no_ref modes.
# Usage: bash shell/conservation.sh [--config config/config.yaml]
set -euo pipefail

CONFIG="config/config.yaml"
while [[ $# -gt 0 ]]; do
    case "$1" in
        --config) CONFIG="$2"; shift 2 ;;
        *) echo "ERROR: unknown argument: $1" >&2; exit 1 ;;
    esac
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/load_config.sh" "$CONFIG"

CONS_DIR="results/${RUN_NAME}/conservation"
BLAST_DB_ROOT="${BLAST_DB_DIR:-data/blast_db}"
CHIMP_DB_DIR="${BLAST_DB_ROOT}/chimp_db"
MOUSE_DB_DIR="${BLAST_DB_ROOT}/mouse_db"

# Build BLAST databases if not already present (annotation-independent; reused across runs)
if [[ -z "$(ls -A "$CHIMP_DB_DIR" 2>/dev/null)" ]]; then
    echo "[conservation] Building BLAST database for chimp..."
    mkdir -p "$CHIMP_DB_DIR"
    makeblastdb -in "$CHIMP_FASTA" -dbtype nucl -out "${CHIMP_DB_DIR}/chimp_db"
else
    echo "[conservation] Chimp BLAST database already exists, skipping."
fi

if [[ -z "$(ls -A "$MOUSE_DB_DIR" 2>/dev/null)" ]]; then
    echo "[conservation] Building BLAST database for mouse..."
    mkdir -p "$MOUSE_DB_DIR"
    makeblastdb -in "$MOUSE_FASTA" -dbtype nucl -out "${MOUSE_DB_DIR}/mouse_db"
else
    echo "[conservation] Mouse BLAST database already exists, skipping."
fi

run_blast_comparison() {
    local jxn_bed="$1"   # path to conserved_junctions.bed
    local output_dir="$2" # e.g. results/v37/conservation/em

    local fa_out="${output_dir}/conserved_junctions.fa"
    mkdir -p "$output_dir"

    echo "[conservation] Getting flanking sequences: ${jxn_bed} → ${fa_out}"
    bedtools getfasta -fi "$GENOME_FASTA" -bed "$jxn_bed" -fo "$fa_out" -name

    echo "[conservation] BLASTN vs chimp (e-value=${BLAST_EVALUE})..."
    blastn -query "$fa_out" -db "${CHIMP_DB_DIR}/chimp_db" \
        -evalue "${BLAST_EVALUE}" -outfmt 6 -max_target_seqs 1 \
        -out "${output_dir}/chimp_blast_results.tsv"
    blastn -query "$fa_out" -db "${CHIMP_DB_DIR}/chimp_db" \
        -out "${output_dir}/chimp_detailed_alignment.txt" -outfmt 0
    echo "[conservation] Chimp BLASTN done."

    echo "[conservation] BLASTN vs mouse (e-value=${BLAST_EVALUE})..."
    blastn -query "$fa_out" -db "${MOUSE_DB_DIR}/mouse_db" \
        -evalue "${BLAST_EVALUE}" -outfmt 6 -max_target_seqs 1 \
        -out "${output_dir}/mouse_blast_results.tsv"
    blastn -query "$fa_out" -db "${MOUSE_DB_DIR}/mouse_db" \
        -out "${output_dir}/mouse_detailed_alignment.txt" -outfmt 0
    echo "[conservation] Mouse BLASTN done."

    echo "[conservation] Results in ${output_dir}/"
}

run_blast_comparison "${CONS_DIR}/em/conserved_junctions.bed"        "${CONS_DIR}/em"
run_blast_comparison "${CONS_DIR}/em_no_ref/conserved_junctions.bed" "${CONS_DIR}/em_no_ref"

echo "[conservation] All BLASTN comparisons complete."
