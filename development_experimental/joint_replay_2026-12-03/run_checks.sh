#!/usr/bin/env bash
# Run from the forestsearch repository root. Each check uses a fresh R process.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
study=development_experimental/joint_replay_2026-12-03
Rscript --vanilla "$study/test_joint_contract.R" > "$study/results/joint_contract.txt"
Rscript --vanilla "$study/test_joint_engine.R"
Rscript --vanilla "$study/test_dina.R"
Rscript --vanilla "$study/test_grf.R"
Rscript --vanilla development_experimental/cox_mr_unequal_2026-12-03/test_forest_identifier.R > "$study/results/fixed_grid.txt"
