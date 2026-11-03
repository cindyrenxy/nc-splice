#!/usr/bin/env bash
# SUPERSEDED by the Snakemake data-preparation stage (`snakemake download`), which
# verifies every file against config/samples.tsv / reference MD5s and resumes partial
# downloads. Kept for reference; this script does no checksum verification, and its
# chimp note (GCA_028858775.2) does not match the RefSeq assembly used historically
# (GCF_028858775.2, see config/config.yaml).
#
# Tier 1 data preparation — annotation-independent, run once.
# Downloads reference genomes, GENCODE annotations, and Geuvadis FASTQs.
# Edit the paths below to match your storage layout before running.
#
# Usage:
#   bash prepare_data.sh [--mode refs|fastq|all] [--config config/config.yaml]
#
# Modes (default: all):
#   refs   — download reference genomes and GENCODE GTFs only
#   fastq  — download Geuvadis FASTQ files only
#   all    — download everything

set -euo pipefail

CONFIG="config/config.yaml"
MODE="all"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --mode)   MODE="$2";   shift 2 ;;
        --config) CONFIG="$2"; shift 2 ;;
        *) echo "ERROR: unknown argument: $1" >&2; exit 1 ;;
    esac
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/shell/load_config.sh" "$CONFIG"

REFS_DIR="data/refs"
mkdir -p "$REFS_DIR"

log() { echo "[prepare_data $(date '+%H:%M:%S')] $*"; }

#######################################
# Reference genomes and annotations
#######################################
if [[ "$MODE" == "all" || "$MODE" == "refs" ]]; then

    # GRCh38.p13 reference genome (GENCODE)
    if [[ ! -f "${REFS_DIR}/GRCh38.p13.genome.fa" ]]; then
        log "Downloading GRCh38.p13 genome..."
        wget -P "$REFS_DIR" \
            "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_37/GRCh38.p13.genome.fa.gz"
        gunzip "${REFS_DIR}/GRCh38.p13.genome.fa.gz"
        log "GRCh38.p13 genome ready."
    else
        log "GRCh38.p13 genome already present."
    fi

    # GENCODE v37 annotation GTF
    if [[ ! -f "${REFS_DIR}/gencode.v37.annotation.gtf" ]]; then
        log "Downloading GENCODE v37 GTF..."
        wget -P "$REFS_DIR" \
            "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_37/gencode.v37.annotation.gtf.gz"
        gunzip "${REFS_DIR}/gencode.v37.annotation.gtf.gz"
        log "GENCODE v37 GTF ready."
    else
        log "GENCODE v37 GTF already present."
    fi

    # GENCODE v42 annotation GTF (optional; needed for v42 run)
    if [[ ! -f "${REFS_DIR}/gencode.human.v42.annotation.gtf" ]]; then
        log "Downloading GENCODE v42 GTF..."
        wget -P "$REFS_DIR" \
            "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_42/gencode.v42.annotation.gtf.gz"
        gunzip "${REFS_DIR}/gencode.v42.annotation.gtf.gz"
        mv "${REFS_DIR}/gencode.v42.annotation.gtf" "${REFS_DIR}/gencode.human.v42.annotation.gtf"
        log "GENCODE v42 GTF ready."
    else
        log "GENCODE v42 GTF already present."
    fi

    # Chimpanzee genome (mPanTro3-v2.0)
    # NOTE: obtain the mPanTro3-v2.0 assembly from NCBI (accession GCA_028858775.2)
    # and place it at data/refs/mPanTro3-v2.0.fa
    if [[ ! -f "${REFS_DIR}/mPanTro3-v2.0.fa" ]]; then
        log "WARNING: chimpanzee genome not found at ${REFS_DIR}/mPanTro3-v2.0.fa"
        log "         Download GCA_028858775.2 from NCBI and place it there."
    fi

    # Mouse genome (GRCm39)
    if [[ ! -f "${REFS_DIR}/GRCm39.genome.fa" ]]; then
        log "Downloading GRCm39 mouse genome..."
        wget -P "$REFS_DIR" \
            "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M27/GRCm39.genome.fa.gz"
        gunzip "${REFS_DIR}/GRCm39.genome.fa.gz"
        log "GRCm39 genome ready."
    else
        log "GRCm39 genome already present."
    fi

fi

#######################################
# Geuvadis FASTQ files
#######################################
if [[ "$MODE" == "all" || "$MODE" == "fastq" ]]; then

    FASTQ_DEST="${FASTQ_DIR}"
    mkdir -p "$FASTQ_DEST"

    # ENA FTP URL pattern for ERR1880XX samples
    ENA_BASE="ftp://ftp.sra.ebi.ac.uk/vol1/fastq"

    # shellcheck disable=SC2086
    for num in ${SAMPLES}; do
        sample_id="${SAMPLE_PREFIX}${num}"
        r1="${FASTQ_DEST}/${sample_id}_1.fastq.gz"
        r2="${FASTQ_DEST}/${sample_id}_2.fastq.gz"

        if [[ -f "$r1" && -f "$r2" ]]; then
            log "${sample_id}: already present, skipping."
            continue
        fi

        # ENA directory path: ERR188/ERR188023 for accessions < ERR188100
        dir_prefix="${sample_id:0:6}"
        log "Downloading ${sample_id}..."
        wget -q -P "$FASTQ_DEST" \
            "${ENA_BASE}/${dir_prefix}/${sample_id}/${sample_id}_1.fastq.gz" || \
        wget -q -P "$FASTQ_DEST" \
            "${ENA_BASE}/${dir_prefix}/00${sample_id: -1}/${sample_id}/${sample_id}_1.fastq.gz"

        wget -q -P "$FASTQ_DEST" \
            "${ENA_BASE}/${dir_prefix}/${sample_id}/${sample_id}_2.fastq.gz" || \
        wget -q -P "$FASTQ_DEST" \
            "${ENA_BASE}/${dir_prefix}/00${sample_id: -1}/${sample_id}/${sample_id}_2.fastq.gz"

        log "${sample_id}: done."
    done

fi

log "Data preparation complete."
log "Reference genomes and GTFs in ${REFS_DIR}/"
log "FASTQs in ${FASTQ_DIR}/"
