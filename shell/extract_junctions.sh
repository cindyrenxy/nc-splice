#!/usr/bin/env bash
# Merge sorted BAMs with TieBrush, filter to MANE genes, extract junctions
# with TieCov. Processes all four analysis modes in one run.
# Usage: bash shell/extract_junctions.sh [--config config/config.yaml]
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

ALIGN_DIR="results/${RUN_NAME}/alignment"
JXN_DIR="results/${RUN_NAME}/junctions"
MANE_BED="results/${RUN_NAME}/mane/mane.genes.bed"
REF_BAM_LIST="${ALIGN_DIR}/ref_sorted/bam_list.txt"
NO_REF_BAM_LIST="${ALIGN_DIR}/no_ref_sorted/bam_list.txt"

#######################################################
# ALIGNMENT WITH REFERENCE
#######################################################

## default mode
OUT="${JXN_DIR}/ref/default"
mkdir -p "$OUT"
echo "[junctions] ref/default: merging..."
"${TIEBRUSH_BIN}" -o "${OUT}/merged_default.bam" "$REF_BAM_LIST"
samtools view -@ 8 -b -L "$MANE_BED" "${OUT}/merged_default.bam" \
    -o "${OUT}/filtered_merged_default.bam"
"${TIECOV_BIN}" \
    -j "${OUT}/filtered.out.junctions.bed" \
    -s "${OUT}/filtered.out.sample.bed" \
    -c "${OUT}/filtered.out.coverage.bedgraph" \
    "${OUT}/filtered_merged_default.bam"

## edge-matching mode (-E preserves non-canonical junctions at read edges)
OUT="${JXN_DIR}/ref/edge_matching"
mkdir -p "$OUT"
echo "[junctions] ref/edge_matching: merging..."
"${TIEBRUSH_BIN}" -E -o "${OUT}/merged.bam" "$REF_BAM_LIST"
samtools view -@ 8 -b -L "$MANE_BED" "${OUT}/merged.bam" \
    -o "${OUT}/filtered_merged.bam"
"${TIECOV_BIN}" \
    -j "${OUT}/out.junctions.bed" \
    -s "${OUT}/out.sample.bed" \
    -c "${OUT}/out.coverage.bedgraph" \
    "${OUT}/merged.bam"
"${TIECOV_BIN}" \
    -j "${OUT}/filtered.out.junctions.bed" \
    -s "${OUT}/filtered.out.sample.bed" \
    -c "${OUT}/filtered.out.coverage.bedgraph" \
    "${OUT}/filtered_merged.bam"

#######################################################
# ALIGNMENT WITHOUT REFERENCE
#######################################################

## default mode
OUT="${JXN_DIR}/no_ref/default"
mkdir -p "$OUT"
echo "[junctions] no_ref/default: merging..."
"${TIEBRUSH_BIN}" -o "${OUT}/merged_default.bam" "$NO_REF_BAM_LIST"
samtools view -@ 8 -b -L "$MANE_BED" "${OUT}/merged_default.bam" \
    -o "${OUT}/filtered_merged_default.bam"
"${TIECOV_BIN}" \
    -j "${OUT}/filtered.out.junctions.bed" \
    -s "${OUT}/filtered.out.sample.bed" \
    -c "${OUT}/filtered.out.coverage.bedgraph" \
    "${OUT}/filtered_merged_default.bam"

## edge-matching mode
OUT="${JXN_DIR}/no_ref/edge_matching"
mkdir -p "$OUT"
echo "[junctions] no_ref/edge_matching: merging..."
"${TIEBRUSH_BIN}" -E -o "${OUT}/merged.bam" "$NO_REF_BAM_LIST"
samtools view -@ 8 -b -L "$MANE_BED" "${OUT}/merged.bam" \
    -o "${OUT}/filtered_merged.bam"
"${TIECOV_BIN}" \
    -j "${OUT}/filtered.out.junctions.bed" \
    -s "${OUT}/filtered.out.sample.bed" \
    -c "${OUT}/filtered.out.coverage.bedgraph" \
    "${OUT}/filtered_merged.bam"

echo "[junctions] Done. Junction BEDs in ${JXN_DIR}/"
