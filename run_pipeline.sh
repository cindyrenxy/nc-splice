#!/usr/bin/env bash
# Tier 2 master runner — annotation-dependent analysis pipeline.
# Reads a config file and runs the complete pipeline for one annotation version.
# Outputs are namespaced under results/{run_name}/, figures/{run_name}/, logs/{run_name}/.
#
# Usage:
#   bash run_pipeline.sh [--config config/config.yaml] [--mode MODE]
#
# Modes (default: all):
#   all           — run every stage in order
#   mane          — MANE extraction + analysis only
#   alignment     — HISAT2 alignment + sort only
#   junctions     — junction extraction only (requires alignment)
#   analysis      — sample_analysis + MANE validation (requires junctions)
#   conservation  — BLAST conservation (requires analysis)
#
# Before running:
#   1. Activate the nc-splice conda environment
#   2. Run prepare_data.sh to download reference genomes and FASTQs
#   3. Edit config/config.yaml to set fastq_dir and genome paths

set -euo pipefail

CONFIG="config/config.yaml"
MODE="all"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --config) CONFIG="$2"; shift 2 ;;
        --mode)   MODE="$2";   shift 2 ;;
        *) echo "ERROR: unknown argument: $1" >&2; exit 1 ;;
    esac
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/shell/load_config.sh" "$CONFIG"

# Derived output roots (never set in config — always computed here)
RESULTS_DIR="results/${RUN_NAME}"
FIGURES_DIR="figures/${RUN_NAME}"
LOGS_DIR="logs/${RUN_NAME}"
MANE_DIR="${RESULTS_DIR}/mane"
ALIGN_DIR="${RESULTS_DIR}/alignment"
JXN_DIR="${RESULTS_DIR}/junctions"
CONS_DIR="${RESULTS_DIR}/conservation"

mkdir -p "$RESULTS_DIR" "$FIGURES_DIR" "$LOGS_DIR"

log() { echo "[run_pipeline $(date '+%H:%M:%S')] $*"; }
step() { log "=== $* ==="; }

run_step() {
    # run_step <label> <command...>
    local label="$1"; shift
    local logfile="${LOGS_DIR}/${label}.log"
    step "$label"
    "$@" 2>&1 | tee "$logfile"
    log "Completed: ${label} (log: ${logfile})"
}

##############################################
# STAGE: mane — MANE extraction + analysis
##############################################
if [[ "$MODE" == "all" || "$MODE" == "mane" ]]; then
    run_step "prepare_mane" \
        bash "${SCRIPT_DIR}/shell/prepare_mane.sh" --config "$CONFIG"

    run_step "mane_analysis" \
        python3 "${SCRIPT_DIR}/scripts/mane_analysis.py" \
            --mane-gtf  "${MANE_DIR}/mane.gtf" \
            --genome    "$GENOME_FASTA" \
            --outdir    "$MANE_DIR" \
            --figures   "$FIGURES_DIR" \
            --run-name  "$RUN_NAME"
fi

##############################################
# STAGE: alignment — HISAT2 + sort
##############################################
if [[ "$MODE" == "all" || "$MODE" == "alignment" ]]; then
    # Build annotation-aware HISAT2 index (ref mode; depends on annotation_gtf)
    step "hisat2_index_ref"
    INDEX_DIR="${ALIGN_DIR}/hisat2_index_ref"
    mkdir -p "$INDEX_DIR"
    if [[ ! -f "${INDEX_DIR}/hg38.1.ht2" ]]; then
        log "Building annotation-aware HISAT2 index..."
        hisat2_extract_splice_sites.py "$ANNOTATION_GTF" > "${INDEX_DIR}/splice_sites.txt"
        hisat2_extract_exons.py        "$ANNOTATION_GTF" > "${INDEX_DIR}/exons.txt"
        hisat2-build \
            --ss   "${INDEX_DIR}/splice_sites.txt" \
            --exon "${INDEX_DIR}/exons.txt" \
            "$GENOME_FASTA" "${INDEX_DIR}/hg38" \
            2>&1 | tee "${LOGS_DIR}/hisat2_index_ref.log"
    else
        log "Annotation-aware HISAT2 index already exists, skipping."
    fi

    run_step "alignment_ref" \
        bash "${SCRIPT_DIR}/shell/alignment.sh" --mode ref --config "$CONFIG"

    run_step "sort_ref" \
        bash "${SCRIPT_DIR}/shell/sort.sh" --mode ref --config "$CONFIG"

    run_step "alignment_no_ref" \
        bash "${SCRIPT_DIR}/shell/alignment.sh" --mode no_ref --config "$CONFIG"

    run_step "sort_no_ref" \
        bash "${SCRIPT_DIR}/shell/sort.sh" --mode no_ref --config "$CONFIG"
fi

##############################################
# STAGE: junctions — TieBrush + TieCov
##############################################
if [[ "$MODE" == "all" || "$MODE" == "junctions" ]]; then
    run_step "extract_junctions" \
        bash "${SCRIPT_DIR}/shell/extract_junctions.sh" --config "$CONFIG"
fi

##############################################
# STAGE: analysis — sample analysis + MANE validation
##############################################
if [[ "$MODE" == "all" || "$MODE" == "analysis" ]]; then
    run_step "sample_analysis" \
        python3 "${SCRIPT_DIR}/scripts/sample_analysis.py" \
            --ref-default-dir    "${JXN_DIR}/ref/default" \
            --ref-em-dir         "${JXN_DIR}/ref/edge_matching" \
            --no-ref-default-dir "${JXN_DIR}/no_ref/default" \
            --no-ref-em-dir      "${JXN_DIR}/no_ref/edge_matching" \
            --genome             "$GENOME_FASTA" \
            --mane-analysis      "${MANE_DIR}/splice_pair_analysis.csv" \
            --mane-sites         "${MANE_DIR}/splice_sites.mane.csv" \
            --min-junction-reads "$MIN_JUNCTION_READS" \
            --figures            "$FIGURES_DIR"

    run_step "mane_non_canonical" \
        python3 "${SCRIPT_DIR}/scripts/mane_non_canonical_type_distribution.py" \
            --mane-analysis  "${MANE_DIR}/splice_pair_analysis.csv" \
            --em-dir         "${JXN_DIR}/ref/edge_matching" \
            --em-no-ref-dir  "${JXN_DIR}/no_ref/edge_matching" \
            --figures        "$FIGURES_DIR"

    run_step "mane_validated" \
        python3 "${SCRIPT_DIR}/scripts/mane_validated_junction.py" \
            --em-dir         "${JXN_DIR}/ref/edge_matching" \
            --em-no-ref-dir  "${JXN_DIR}/no_ref/edge_matching" \
            --mane-file      "${MANE_DIR}/splice_sites.mane.csv" \
            --figures        "$FIGURES_DIR"

    run_step "strand_audit" \
        python3 "${SCRIPT_DIR}/scripts/strand_audit.py" \
            --mode ref_default="${JXN_DIR}/ref/default" \
            --mode ref_em="${JXN_DIR}/ref/edge_matching" \
            --mode no_ref_default="${JXN_DIR}/no_ref/default" \
            --mode no_ref_em="${JXN_DIR}/no_ref/edge_matching" \
            --mane-file      "${MANE_DIR}/splice_sites.mane.csv" \
            --min-junction-reads "$MIN_JUNCTION_READS" \
            --out            "${JXN_DIR}/strand_audit.tsv"

    run_step "flank_junctions" \
        python3 "${SCRIPT_DIR}/scripts/flank_conserved_junction.py" \
            --em-csv         "${JXN_DIR}/ref/edge_matching/conserved_non_canonical.csv" \
            --em-out         "${CONS_DIR}/em/conserved_junctions.bed" \
            --em-no-ref-csv  "${JXN_DIR}/no_ref/edge_matching/conserved_non_canonical.csv" \
            --em-no-ref-out  "${CONS_DIR}/em_no_ref/conserved_junctions.bed" \
            --flank          "$FLANK_BP"
fi

##############################################
# STAGE: conservation — BLAST + plots
##############################################
if [[ "$MODE" == "all" || "$MODE" == "conservation" ]]; then
    run_step "conservation_blast" \
        bash "${SCRIPT_DIR}/shell/conservation.sh" --config "$CONFIG"

    run_step "plot_conservation" \
        python3 "${SCRIPT_DIR}/scripts/plot_conservation.py" \
            --em-dir            "${CONS_DIR}/em" \
            --em-no-ref-dir     "${CONS_DIR}/em_no_ref" \
            --figures           "$FIGURES_DIR" \
            --strong-threshold  "$STRONG_CONSERVATION_THRESHOLD" \
            --moderate-threshold "$MODERATE_CONSERVATION_THRESHOLD"
fi

log "Pipeline complete for run_name=${RUN_NAME}."
log "Results: ${RESULTS_DIR}/"
log "Figures: ${FIGURES_DIR}/"
log "Logs:    ${LOGS_DIR}/"
