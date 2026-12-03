#!/usr/bin/env bash
# Run from the repository root. Completed trial checkpoints are preserved.
set -eu
study=development_experimental/cox_six_screened_2026-12-03
run=${1:-"$HOME/Downloads/mr_parallel/cox_six_screened_2026-12-03/campaign"}
mkdir -p "$run"
exec 9>"$run/run.lock"
flock -n 9
session=$(mktemp -d "$run/session-XXXXXXXX")
exec python3 development_experimental/cox_mr_high_precision_2026-12-03/monitor.py "$study/run.R" "$session" production
