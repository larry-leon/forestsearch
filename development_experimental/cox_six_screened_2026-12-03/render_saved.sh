#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
Rscript --vanilla code/export.R . results
Rscript --vanilla code/covariance_check.R results
python3 code/summarize.py results gaussian_records
python3 code/resolution.py results gaussian_records
python3 code/validate_results.py .
python3 code/publication.py .
quarto render REPORT_six_candidate_Cox_comparison.qmd --to pdf --no-execute
quarto render SUPPLEMENT_six_candidate_complement.qmd --to pdf --no-execute
