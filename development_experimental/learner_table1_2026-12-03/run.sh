#!/usr/bin/env bash
# Starts (or resumes) a finite local user service. No scheduler changes to other jobs.
set -euo pipefail
repo="$HOME/Documents/GitHub/forestsearch"
study="development_experimental/learner_table1_2026-12-03"
unit=forestsearch-learner-table1-v01
mode=${1:-launch}
workers=${2:-28}
root=$(git rev-parse --show-toplevel)
branch=$(git branch --show-current)
if [[ "$root" != "$repo" || "$branch" != experimental/mr-development ]]; then
  echo "Expected $repo on experimental/mr-development; found $root on $branch." >&2
  exit 2
fi
cd "$repo"
if [[ ! "$workers" =~ ^([1-9]|1[0-9]|2[0-8])$ ]]; then
  echo "Choose 1 through 28 workers for the concurrent S4 allocation." >&2
  exit 2
fi
case "$mode" in
  launch)
    systemd-run --user --unit="$unit" --description="Paired DINA and GRF Table 1 trials" \
      --collect --service-type=exec --working-directory="$repo" \
      --property=Nice=15 --property="CPUQuota=${workers}00%" --property=Restart=on-failure --property=RestartSec=20s \
      --property=StartLimitIntervalSec=10min --property=StartLimitBurst=3 \
      /bin/bash "$repo/$study/run.sh" foreground "$workers"
    ;;
  status)
    systemctl --user status --no-pager "$unit" || true
    if [[ -d "$study/campaign/checkpoints" ]]; then
      for dir in "$study/campaign/checkpoints"/k_*; do
        [[ -d "$dir" ]] || continue
        n=$(find "$dir" -mindepth 1 -maxdepth 1 -type f -name 'rep_*.rds' -printf . | wc -c)
        echo "${dir##*/}: $n / 10000"
      done
    fi
    ;;
  foreground)
    mkdir -p "$study/campaign/logs"
    exec 9>"$study/campaign/lock"
    if ! flock -n 9; then
      echo "A Table 1 coordinator already holds the campaign lock." >&2
      exit 0
    fi
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    export BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 RCPP_PARALLEL_NUM_THREADS=1
    export OMP_THREAD_LIMIT=1 _R_CHECK_LIMIT_CORES_=TRUE
    session=$(date -u +%Y%m%dT%H%M%SZ)-$$
    log="$study/campaign/logs/$session.log"
    # Rotation is by session. A restart keeps each finished trial and its log.
    echo "$log"
    status=0
    Rscript --vanilla "$study/run_campaign.R" "$workers" "$session" >>"$log" 2>&1 || status=$?
    printf '%s\t%s\t%s\n' "$(date -u +%FT%TZ)" "$session" "$status" >> "$study/campaign/logs/exits.tsv"
    exit "$status"
    ;;
  *)
    echo "Usage: bash $study/run.sh {launch|status|foreground} [workers]" >&2
    exit 2
    ;;
esac
