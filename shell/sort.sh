#!/usr/bin/env bash
# Sort SAM files to indexed BAMs and write bam_list.txt.
# Usage: bash shell/sort.sh --mode ref|no_ref [--config config/config.yaml]
set -euo pipefail

CONFIG="config/config.yaml"
MODE=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --mode)   MODE="$2";   shift 2 ;;
        --config) CONFIG="$2"; shift 2 ;;
        *) echo "ERROR: unknown argument: $1" >&2; exit 1 ;;
    esac
done

[[ -z "$MODE" ]] && { echo "Usage: $0 --mode ref|no_ref [--config path]" >&2; exit 1; }

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/load_config.sh" "$CONFIG"

ALIGN_DIR="results/${RUN_NAME}/alignment"

case "$MODE" in
    ref)    INPUT_DIR="${ALIGN_DIR}/ref"; OUTPUT_DIR="${ALIGN_DIR}/ref_sorted" ;;
    no_ref) INPUT_DIR="${ALIGN_DIR}/no_ref"; OUTPUT_DIR="${ALIGN_DIR}/no_ref_sorted" ;;
    *)      echo "ERROR: unknown mode '${MODE}'" >&2; exit 1 ;;
esac

mkdir -p "$OUTPUT_DIR"
export OUTPUT_DIR

sort_sam() {
    local sam_file="$1"
    local filename
    filename="$(basename "$sam_file")"
    local prefix="${filename%.sam}"
    local bam_file="${OUTPUT_DIR}/${prefix}.sorted.bam"
    echo "[sort] ${filename} → $(basename "$bam_file")"
    samtools sort -o "$bam_file" "$sam_file"
    samtools index "$bam_file"
}

export -f sort_sam

echo "[sort] Sorting SAMs in ${INPUT_DIR} (jobs=${PARALLEL_JOBS})..."
find "$INPUT_DIR" -name "*.sam" | parallel -j "${PARALLEL_JOBS}" sort_sam

# Write bam_list.txt — consumed by extract_junctions.sh
find "$OUTPUT_DIR" -name "*.sorted.bam" | sort > "${OUTPUT_DIR}/bam_list.txt"
echo "[sort] bam_list.txt written ($(wc -l < "${OUTPUT_DIR}/bam_list.txt") entries)"
echo "[sort] Done. Sorted BAMs in ${OUTPUT_DIR}/"
