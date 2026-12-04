#!/usr/bin/env bash
# Focused v02 checks, run from the forestsearch repository root.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
study=development_experimental/joint_replay_2026-12-03
Rscript --vanilla "$study/test_cox_dina_derivative.R"
Rscript --vanilla "$study/test_cox_dina_pipeline.R"
Rscript --vanilla "$study/test_grf_contributions.R"
