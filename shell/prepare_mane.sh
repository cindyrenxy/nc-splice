#!/usr/bin/env bash
# Extract MANE Select exons and gene coordinates from the GENCODE GTF.
# Processes one annotation version per run (determined by config run_name).
# Usage: bash shell/prepare_mane.sh [--config config/config.yaml]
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

# GNU tools required: gawk (3-arg match) and GNU grep (-P). Both are in
# envs/nc-splice.yaml / the Docker image; BSD (macOS) and mawk (Ubuntu) versions fail.
command -v gawk >/dev/null || { echo "ERROR: gawk is required" >&2; exit 1; }
echo x | grep -qP 'x' 2>/dev/null || { echo "ERROR: GNU grep with -P support is required" >&2; exit 1; }

MANE_DIR="results/${RUN_NAME}/mane"
mkdir -p "$MANE_DIR"

echo "[prepare_mane] Extracting MANE Select exons from ${ANNOTATION_GTF}..."
awk -F '\t' '$3 == "exon" && $9 ~ /tag "MANE_Select"/' \
    "$ANNOTATION_GTF" > "${MANE_DIR}/mane.gtf"
echo "[prepare_mane]   → ${MANE_DIR}/mane.gtf ($(wc -l < "${MANE_DIR}/mane.gtf") lines)"

echo "[prepare_mane] Extracting MANE Select gene IDs..."
grep -w 'tag "MANE_Select"' "$ANNOTATION_GTF" \
    | grep -oP 'gene_id "\K[^"]+' \
    | sort | uniq > "${MANE_DIR}/mane.gene_ids.txt"
echo "[prepare_mane]   → ${MANE_DIR}/mane.gene_ids.txt ($(wc -l < "${MANE_DIR}/mane.gene_ids.txt") genes)"

echo "[prepare_mane] Extracting MANE Select gene BED coordinates..."
awk -F '\t' '$3 == "gene"' "$ANNOTATION_GTF" \
    | grep -Ff "${MANE_DIR}/mane.gene_ids.txt" \
    | gawk -F '\t' '{match($9, /gene_id "([^"]+)"/, a); print $1, $4-1, $5, $7, a[1]}' OFS="\t" \
    | sort | uniq | sort -k1,1 -k2,2n > "${MANE_DIR}/mane.genes.bed"
echo "[prepare_mane]   → ${MANE_DIR}/mane.genes.bed ($(wc -l < "${MANE_DIR}/mane.genes.bed") genes)"

echo "[prepare_mane] Done. All MANE outputs in ${MANE_DIR}/"
