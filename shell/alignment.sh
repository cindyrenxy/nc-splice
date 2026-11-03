#!/usr/bin/env bash
# Align Geuvadis RNA-seq samples with HISAT2 in ref or no-ref mode.
# For ref mode: uses the annotation-aware HISAT2 index built by run_pipeline.sh.
# For no-ref mode: builds a genome-only index, then aligns.
# Usage: bash shell/alignment.sh --mode ref|no_ref [--config config/config.yaml]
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

if [[ -z "$MODE" ]]; then
    echo "Usage: $0 --mode ref|no_ref [--config path]" >&2; exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/load_config.sh" "$CONFIG"

ALIGN_DIR="results/${RUN_NAME}/alignment"

if [[ "$MODE" == "ref" ]]; then
    INDEX="${ALIGN_DIR}/hisat2_index_ref/hg38"
    OUTPUT_DIR="${ALIGN_DIR}/ref"
    mkdir -p "$OUTPUT_DIR"
    echo "[alignment] ref mode: using index ${INDEX}"

elif [[ "$MODE" == "no_ref" ]]; then
    # Genome-only index is annotation-independent: shared across runs, built once.
    NO_REF_DIR="${NO_REF_INDEX_DIR:-data/indexes/hisat2_no_ref}"
    INDEX="${NO_REF_DIR}/hg38"
    OUTPUT_DIR="${ALIGN_DIR}/no_ref"
    mkdir -p "$OUTPUT_DIR" "$NO_REF_DIR"
    if [[ -f "${INDEX}.1.ht2" ]]; then
        echo "[alignment] no_ref mode: reusing genome-only HISAT2 index ${INDEX}"
    else
        echo "[alignment] no_ref mode: building genome-only HISAT2 index..."
        hisat2-build "$GENOME_FASTA" "$INDEX"
        echo "[alignment] Index built at ${INDEX}"
    fi

else
    echo "ERROR: unknown mode '${MODE}' (expected ref or no_ref)" >&2; exit 1
fi

export INDEX OUTPUT_DIR FASTQ_DIR SAMPLE_PREFIX

align_sample() {
    local sample="$1"
    local sample_id="${SAMPLE_PREFIX}${sample}"
    local out="${OUTPUT_DIR}/${sample_id}.sam"
    echo "[alignment] ${sample_id}..."
    hisat2 -x "${INDEX}" \
        -1 "${FASTQ_DIR}/${sample_id}_1.fastq.gz" \
        -2 "${FASTQ_DIR}/${sample_id}_2.fastq.gz" \
        -S "${out}"
}

export -f align_sample

echo "[alignment] Aligning $(wc -w <<< "${SAMPLES}") samples in parallel (jobs=${PARALLEL_JOBS})..."
# SAMPLES is a space-separated string from config; word-split intentionally here
# shellcheck disable=SC2086
parallel -j "${PARALLEL_JOBS}" align_sample ::: ${SAMPLES}

echo "[alignment] Done. SAMs in ${OUTPUT_DIR}/"
