#!/usr/bin/env bash
# Tier 2 master runner — annotation-dependent analysis pipeline.
# Reads a config file and runs the complete pipeline for one annotation version.
# Outputs are namespaced under results/{run_name}/, figures/{run_name}/, logs/{run_name}/.
#
# Usage:
#   bash run_pipeline.sh [--config config/config.yaml] [--mode MODE]
#
# Modes (pipeline stages; default: all). This runner always processes both
# alignment modes (ref and no_ref); for one alignment mode use Snakemake with
# --config 'alignment_modes=[no_ref]' (see README).
#   all           — run every stage in order
#   mane          — MANE extraction + analysis only
#   alignment     — HISAT2 alignment + sort only
#   junctions     — junction extraction only (requires alignment)
#   analysis      — sample_analysis + MANE validation (requires junctions)
#   conservation  — BLAST conservation (requires analysis)
#
# The Snakemake workflow is the primary way to run the analysis (see README); this is a
# linear alternative that does not download anything. Before running:
#   1. Use the Docker image, or activate the nc-splice environment (envs/nc-splice.yaml)
#      with tiebrush/tiecov on PATH; check with: bash shell/check_tools.sh
#   2. Download and verify the inputs: snakemake download --configfile config/config.yaml
#      --cores 4 --resources downloads=4 (prepare_data.sh is superseded)
#   3. Set fastq_dir and the genome paths in the config for your machine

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
    # Every alignment mode and TieBrush style is analysed on its own (same CLIs as
    # the Snakemake rules). This runner always processes both modes; to run one
    # mode only use Snakemake: --config 'alignment_modes=[no_ref]'.
    for AM in ref no_ref; do
        SFX=""; [[ "$AM" == "no_ref" ]] && SFX="_no_ref"
        for STYLE in default edge_matching; do
            TAG="default"; [[ "$STYLE" == "edge_matching" ]] && TAG="em"
            run_step "sample_analysis_${AM}_${STYLE}" \
                python3 "${SCRIPT_DIR}/scripts/sample_analysis.py" \
                    --junctions          "${JXN_DIR}/${AM}/${STYLE}/filtered.out.junctions.bed" \
                    --outdir             "${JXN_DIR}/${AM}/${STYLE}" \
                    --genome             "$GENOME_FASTA" \
                    --mane-analysis      "${MANE_DIR}/splice_pair_analysis.csv" \
                    --mane-sites         "${MANE_DIR}/splice_sites.mane.csv" \
                    --min-junction-reads "$MIN_JUNCTION_READS" \
                    --heatmap            "${FIGURES_DIR}/filtered_sample_heatmap_${TAG}${SFX}.png" \
                    --barplot            "${FIGURES_DIR}/filtered_sample_analysis_${TAG}${SFX}.png" \
                    --alignment-mode     "$AM" \
                    --style              "$STYLE"
        done

        EM_DIR="${JXN_DIR}/${AM}/edge_matching"
        run_step "mane_non_canonical_${AM}" \
            python3 "${SCRIPT_DIR}/scripts/mane_non_canonical_type_distribution.py" \
                --mane-analysis  "${MANE_DIR}/splice_pair_analysis.csv" \
                --seqs           "${EM_DIR}/filtered_splice_pair_seqs.txt" \
                --alignment-mode "$AM" \
                --out            "${FIGURES_DIR}/non_canonical_distribution${SFX}.png"

        run_step "mane_validated_${AM}" \
            python3 "${SCRIPT_DIR}/scripts/mane_validated_junction.py" \
                --seqs           "${EM_DIR}/filtered_splice_pair_seqs.txt" \
                --mane-file      "${MANE_DIR}/splice_sites.mane.csv" \
                --out-csv        "${EM_DIR}/conserved_non_canonical.csv" \
                --figure         "${FIGURES_DIR}/conserved_non_canonical_distribution${SFX}.png" \
                --alignment-mode "$AM"

        run_step "strand_audit_${AM}" \
            python3 "${SCRIPT_DIR}/scripts/strand_audit.py" \
                --mode "${AM}_default=${JXN_DIR}/${AM}/default" \
                --mode "${AM}_em=${JXN_DIR}/${AM}/edge_matching" \
                --mane-file          "${MANE_DIR}/splice_sites.mane.csv" \
                --min-junction-reads "$MIN_JUNCTION_READS" \
                --out                "${JXN_DIR}/${AM}/strand_audit.tsv"

        run_step "flank_junctions_${AM}" \
            python3 "${SCRIPT_DIR}/scripts/flank_conserved_junction.py" \
                --csv   "${EM_DIR}/conserved_non_canonical.csv" \
                --out   "${CONS_DIR}/em${SFX}/conserved_junctions.bed" \
                --flank "$FLANK_BP"
    done
fi

##############################################
# STAGE: conservation — BLAST + plots
##############################################
if [[ "$MODE" == "all" || "$MODE" == "conservation" ]]; then
    run_step "conservation_blast" \
        bash "${SCRIPT_DIR}/shell/conservation.sh" --config "$CONFIG"

    for AM in ref no_ref; do
        SFX=""; [[ "$AM" == "no_ref" ]] && SFX="_no_ref"
        run_step "plot_conservation_${AM}" \
            python3 "${SCRIPT_DIR}/scripts/plot_conservation.py" \
                --chimp-tsv          "${CONS_DIR}/em${SFX}/chimp_blast_results.tsv" \
                --mouse-tsv          "${CONS_DIR}/em${SFX}/mouse_blast_results.tsv" \
                --junctions-csv      "${JXN_DIR}/${AM}/edge_matching/conserved_non_canonical.csv" \
                --chimp-out          "${FIGURES_DIR}/chimp_eval${SFX}.png" \
                --mouse-out          "${FIGURES_DIR}/mouse_eval${SFX}.png" \
                --alignment-mode     "$AM" \
                --strong-threshold   "$STRONG_CONSERVATION_THRESHOLD" \
                --moderate-threshold "$MODERATE_CONSERVATION_THRESHOLD"
    done
fi

log "Pipeline complete for run_name=${RUN_NAME}."
log "Results: ${RESULTS_DIR}/"
log "Figures: ${FIGURES_DIR}/"
log "Logs:    ${LOGS_DIR}/"
