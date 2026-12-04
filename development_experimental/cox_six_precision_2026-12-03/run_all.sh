#!/usr/bin/env bash
# Run from the forestsearch root. Resumes exact streams; full 5k summary gates the second stage.
set -euo pipefail
study=development_experimental/cox_six_precision_2026-12-03
run=${1:-"$HOME/Downloads/mr_parallel/cox_six_precision_2026-12-03/campaign"}
[[ "$(git branch --show-current)" == experimental/mr-development ]]
mkdir -p "$run"
exec 8>"$run/orchestration.lock"
flock -n 8
for n in 5000 10000; do
  if [[ ! -f "$run/milestone_$n/VALIDATED" ]]; then
    # Another launcher may already be running the current stage.
    flock "$run/run.lock" true
    if ! python3 - "$run" "$n" <<'PY'
from pathlib import Path
import sys
r=Path(sys.argv[1]); n=int(sys.argv[2])
low=3007 if n==5000 else 15007
sys.exit(0 if all((r/'checkpoints'/f'{i:04d}.rds').is_file() for i in range(low,3*n+7)) else 1)
PY
    then
      bash "$study/run_stage.sh" "$n" "$run"
    fi
  fi
  bash "$study/finish_stage.sh" "$run" "$n"
done
