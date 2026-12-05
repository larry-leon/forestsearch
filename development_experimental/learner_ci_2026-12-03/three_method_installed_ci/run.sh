#!/usr/bin/env bash
# One fresh fixed-draw GBSG application, using the installed interface for all methods.
# Arguments: [unused results directory [unused full-fit directory [forest|DINA|GRF]]]
set -eu
study=$(cd -- "$(dirname -- "$0")" && pwd -P)
repo=$(cd -- "$study/../../.." && pwd -P)
scratch="$repo/dev/scratch/three_method_installed_ci"
export GBSG_FORESTSEARCH_LIB="${GBSG_FORESTSEARCH_LIB:-$scratch/lib}"
test -f "$GBSG_FORESTSEARCH_LIB/forestsearch/DESCRIPTION"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
results=${1:-$study/results}
native=${2:-$scratch/native}
if (( $# > 2 )); then shift 2; else set --; fi
exec Rscript --vanilla "$study/../gbsg_70workers/run.R" --installed "$results" "$native" "$@"
