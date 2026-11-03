#!/usr/bin/env bash
# Download a file with resume + MD5 verification and an atomic final rename.
#
# Usage: bash shell/fetch_verified.sh URL MD5 OUT [--gunzip]
#   MD5      expected md5 of the downloaded bytes (the .gz for compressed files),
#            or "-" to skip verification (logged as a warning).
#   --gunzip decompress after verification (OUT is the uncompressed path).
#
# Partial-download handling:
#   * bytes are written to OUT.part (or OUT.gz.part); OUT appears only after the
#     checksum passes, so a crash never leaves a truncated file at OUT;
#   * a leftover .part from an interrupted run is resumed (curl -C -);
#   * on checksum mismatch the .part is deleted and the download restarted once
#     from scratch; a second mismatch fails the job.
set -euo pipefail

if [[ $# -lt 3 ]]; then
    echo "Usage: $0 URL MD5|- OUT [--gunzip]" >&2; exit 2
fi
URL="$1"; MD5="$2"; OUT="$3"; GUNZIP="${4:-}"

DL="$OUT"; [[ "$GUNZIP" == "--gunzip" ]] && DL="${OUT}.gz"
PART="${DL}.part"
mkdir -p "$(dirname "$OUT")"
log() { echo "[fetch_verified $(date '+%H:%M:%S')] $*"; }

for attempt in 1 2; do
    if [[ -s "$PART" ]]; then
        log "resuming $PART ($(wc -c < "$PART") bytes present)"
    fi
    rc=0
    curl -fL --no-progress-meter --retry 5 --retry-delay 10 --retry-connrefused -C - -o "$PART" "$URL" || rc=$?
    # rc 33/36: server cannot resume; 22 with an existing complete .part can be HTTP 416.
    if [[ $rc -ne 0 && ! -s "$PART" ]]; then
        log "ERROR: download failed (curl exit $rc): $URL"; exit 1
    fi
    if [[ "$MD5" == "-" ]]; then
        [[ $rc -eq 0 ]] || { log "ERROR: curl exit $rc and no checksum to validate .part"; exit 1; }
        log "WARNING: no expected MD5 given; not verified: $URL"
        break
    fi
    got="$(md5sum "$PART" | cut -d' ' -f1)"
    if [[ "$got" == "$MD5" ]]; then
        log "md5 OK ($got) $URL"
        break
    fi
    log "md5 MISMATCH (expected $MD5, got $got; curl exit $rc); discarding $PART"
    rm -f "$PART"
    if [[ $attempt -eq 2 ]]; then
        log "ERROR: checksum still wrong after a fresh download: $URL"; exit 1
    fi
done

if [[ "$GUNZIP" == "--gunzip" ]]; then
    gunzip -c "$PART" > "${OUT}.tmp"
    mv "${OUT}.tmp" "$OUT"
    rm -f "$PART"
else
    mv "$PART" "$OUT"
fi
log "wrote $OUT"
