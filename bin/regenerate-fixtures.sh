#!/usr/bin/env bash
# Regenerate the R fixtures under the pinned library.
#
#   bin/regenerate-fixtures.sh                      # export_datasets.R, then every generate_*.R
#   bin/regenerate-fixtures.sh generate_blup_vif.R  # only the scripts named
#
# The library is METAFOPY_AUDIT_RLIB (default .audit/Rlib at the repository root), installed by src/audit/r/setup.R from
# src/audit/data/r-versions.json. Each generator checks the library against that pin and stops before writing if it differs.
set -euo pipefail

THIS_DIR=$( cd -- "$( dirname -- "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )
ROOT=$( cd -- "$THIS_DIR/.." &> /dev/null && pwd )
RLIB="${METAFOPY_AUDIT_RLIB:-$ROOT/.audit/Rlib}"

if [ ! -d "$RLIB" ]; then
    echo "regenerate-fixtures: the R library $RLIB does not exist; install the pinned library with src/audit/r/setup.R (see src/audit/README.md)" >&2
    exit 1
fi

cd "$ROOT"
export LC_ALL=C.UTF-8
export R_LIBS="$RLIB"

if [ "$#" -gt 0 ]; then
    scripts=("$@")
else
    scripts=(export_datasets.R)
    for f in src/tests/r/generate_*.R; do
        scripts+=("$(basename "$f")")
    done
fi

for name in "${scripts[@]}"; do
    path="src/tests/r/$(basename "$name")"
    if [ ! -f "$path" ]; then
        echo "regenerate-fixtures: $path does not exist" >&2
        exit 1
    fi
    start=$SECONDS
    echo "== $name"
    Rscript "$path"
    echo "== $name: $((SECONDS - start)) s"
done
