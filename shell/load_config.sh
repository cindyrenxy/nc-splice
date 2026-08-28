#!/usr/bin/env bash
# Load a flat YAML config file as shell environment variables.
# Usage: source shell/load_config.sh [config_file]
#
# Requires python3 (included in envs/nc-splice.yaml).
# Works with or without PyYAML installed — parse_config.py falls back
# to a built-in line parser for the flat YAML format we use.

set -euo pipefail

CONFIG_FILE="${1:-config/config.yaml}"

if [[ ! -f "$CONFIG_FILE" ]]; then
    echo "ERROR: config file not found: $CONFIG_FILE" >&2
    exit 1
fi

if ! command -v python3 &>/dev/null; then
    echo "ERROR: python3 is required to load config" >&2
    exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
eval "$(python3 "${SCRIPT_DIR}/parse_config.py" "$CONFIG_FILE")"
