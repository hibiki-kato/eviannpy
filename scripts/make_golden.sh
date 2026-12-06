#!/usr/bin/env bash
set -euo pipefail

if (( $# < 1 )); then
    printf 'Usage: bash %s WORK_DIR [--output GOLDEN_DIR]\n' "$0" >&2
    exit 2
fi

repository=$(cd "$(dirname "$0")/.." && pwd -P)
exec python "$repository/tests/ci_annotation.py" generate "$@"
