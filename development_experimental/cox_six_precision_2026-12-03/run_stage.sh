#!/usr/bin/env bash
set -euo pipefail
stage=${1:?5000 or 10000}
[[ "$stage" == 5000 || "$stage" == 10000 ]]
[[ "$(git branch --show-current)" == experimental/mr-development ]]
study=development_experimental/cox_six_precision_2026-12-03
run=${2:-"$HOME/Downloads/mr_parallel/cox_six_precision_2026-12-03/campaign"}
mkdir -p "$run"
exec 9>"$run/run.lock"
flock -n 9
session=$(mktemp -d "$run/stage-${stage}-XXXXXXXX")
python3 development_experimental/cox_mr_high_precision_2026-12-03/monitor.py "$study/run.R" "$session" "$stage" 2>&1 | tee "$session/run.log"
