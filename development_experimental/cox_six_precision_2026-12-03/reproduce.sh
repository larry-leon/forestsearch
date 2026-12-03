#!/usr/bin/env bash
# Regenerate summaries from lossless saved records. No clinical fitting or Gaussian integration.
set -euo pipefail
study=$(cd "$(dirname "$0")" && pwd)
n=${1:-10000}
out=${2:-"$(mktemp -d)"}
if [[ -d "$study/reference" ]]; then base="$study/reference"; else base="$study/../cox_six_screened_2026-12-03"; fi
[[ "$n" == 5000 || "$n" == 10000 ]]
mkdir -p "$out"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript --vanilla "$study/export.R" "$study" "$base" "$n" "$out"
python3 "$study/score.py" "$base" "$out" "$n"
if [[ -d "$study/provenance/monitor" ]]; then python3 "$study/runtime.py" "$study/provenance/monitor" "$out" "$n"; fi
python3 "$study/report.py" "$out" "$n" --baseline "$base"
for doc in "$out"/REPORT*.qmd "$out"/SUPPLEMENT*.qmd; do quarto render "$doc" --to pdf --no-execute; done
printf 'Regenerated from saved records in %s\n' "$out"
