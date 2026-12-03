#!/usr/bin/env bash
# Run from the forestsearch root. Repeating this command resumes missing checkpoints.
set -euo pipefail
out=${1:-"$HOME/Downloads/mr_parallel/cox_mr_coverage_2026-12-03/campaign"}
study=development_experimental/cox_mr_coverage_2026-12-03
mkdir -p "$out/sessions"
exec 9>"$out/run.lock"
flock -n 9 || { echo 'Another driver already holds the campaign lock.' >&2; exit 1; }
session=$(mktemp -d "$out/sessions/run-XXXXXXXX")
exec python3 development_experimental/cox_mr_high_precision_2026-12-03/monitor.py "$study/run.R" "$session" production
