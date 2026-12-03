#!/usr/bin/env bash
# Re-score frozen records, render the three documents and publish one complete milestone atomically.
set -euo pipefail
run=${1:?absolute campaign directory}; n=${2:?attempts per gap}
study=${PRECISION_SOURCE:-development_experimental/cox_six_precision_2026-12-03}
base=${PRECISION_BASELINE:-development_experimental/cox_six_screened_2026-12-03}
dest="$run/milestone_$n"
if [[ -f "$dest/VALIDATED" ]]; then
  (cd "$dest" && sha256sum --quiet --check MANIFEST.sha256)
  exit 0
fi
out=$(mktemp -d "$run/summary-${n}-XXXXXXXX")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
Rscript --vanilla "$study/export.R" "$run" "$base" "$n" "$out" > "$out/export.log" 2>&1
python3 "$study/score.py" "$base" "$out" "$n" > "$out/scoring.txt"
python3 "$study/runtime.py" "$run" "$out" "$n"
python3 "$study/report.py" "$out" "$n" --baseline "$base"
for doc in "$out"/*.qmd; do
  [[ "$(basename "$doc")" != main_table.qmd ]] || continue
  quarto render "$doc" --to pdf --no-execute > "${doc%.qmd}.render.log" 2>&1
  pdfinfo "${doc%.qmd}.pdf" | awk '/^Pages:/ {if ($2 < 1) exit 1; print}' >> "$out/scoring.txt"
done
(
 cd "$out"
 sha256sum -- *.csv *.csv.gz *.qmd *.pdf scoring.txt > MANIFEST.sha256
 sha256sum --quiet --check MANIFEST.sha256
)
printf '%s attempted per gap; verified combined summary and PDFs.\n' "$n" > "$out/VALIDATED"
[[ ! -e "$dest" ]]
mv -T "$out" "$dest"
