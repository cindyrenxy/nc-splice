#!/usr/bin/env bash
# Verify that every external tool the workflow calls is present at the pinned
# version (envs/nc-splice.yaml; tiebrush from the Dockerfile). Exits non-zero
# on any missing tool or version mismatch.
# Usage: bash shell/check_tools.sh
set -euo pipefail

fail=0
check() {  # check <name> <expected-substring> <command...>
    local name="$1" want="$2"; shift 2
    local got
    if ! got="$("$@" 2>&1 | head -1)"; then got="(failed)"; fi
    if [[ "$got" == *"$want"* ]]; then
        printf '  ok    %-12s %s\n' "$name" "$got"
    else
        printf '  FAIL  %-12s expected "%s", got "%s"\n' "$name" "$want" "$got"; fail=1
    fi
}

echo "[check_tools] $(uname -sm)"
check python      "3.11.10"  python3 --version
check snakemake   "8.30.0"   snakemake --version
check hisat2      "2.2.1"    hisat2 --version
check hisat2-build "2.2.1"   hisat2-build --version
check samtools    "1.21"     samtools --version
check bedtools    "v2.31.1"  bedtools --version
check blastn      "2.16.0"   blastn -version
check makeblastdb "2.16.0"   makeblastdb -version
check gawk        "5.3.1"    gawk --version
check grep        "GNU grep) 3.11" grep --version
check parallel    "20240922" parallel --version
check curl        "8.10.1"   curl --version
check tiebrush    "0.0.7"    tiebrush --version
check tiecov      "tiecov"   bash -c 'tiecov -h 2>&1 | grep -m1 -o tiecov'
check md5sum      "coreutils" md5sum --version
for t in hisat2_extract_splice_sites.py hisat2_extract_exons.py; do
    if command -v "$t" >/dev/null; then printf '  ok    %-12s %s\n' "${t%%.py}" "$(command -v "$t")"; else echo "  FAIL  $t missing"; fail=1; fi
done
python3 - <<'PY' || fail=1
import importlib, sys
want = {"pandas": "2.2.3", "numpy": "1.26.4", "Bio": "1.84", "matplotlib": "3.9.2",
        "seaborn": "0.13.2", "yaml": "6.0.2"}
bad = 0
for mod, ver in want.items():
    got = importlib.import_module(mod).__version__
    print(f"  {'ok  ' if got == ver else 'FAIL'}  {mod:<12} {got}")
    bad |= got != ver
sys.exit(bad)
PY
[[ $fail -eq 0 ]] && echo "[check_tools] all tools present at pinned versions" || { echo "[check_tools] FAILED"; exit 1; }
