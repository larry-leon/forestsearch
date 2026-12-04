#!/usr/bin/env bash
# From the checkout root: bash "$study/finish.sh" final --downloads
# A fixed-ID interim edition can be produced with: finish.sh checkpoint 1000 --downloads
set -euo pipefail
repo="$HOME/Documents/GitHub/forestsearch"
study=development_experimental/learner_table1_2026-12-03
if [[ "$(git rev-parse --show-toplevel)" != "$repo" || "$(git branch --show-current)" != experimental/mr-development ]]; then
  echo 'This study requires the forestsearch checkout on experimental/mr-development.' >&2
  exit 2
fi
cd "$repo"
export LC_ALL=C.UTF-8 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
edition=${1:-final}
if [[ $# -gt 0 ]]; then shift; fi
input="$study/campaign/checkpoints"
date_label=2026-12-03
version=01
destination="$study"
aggregate_args=()
case "$edition" in
  wait-final)
    # A live worker can publish the last checkpoint before its coordinator exits.
    # Failed or suspended runs keep their partial data and cannot produce a final edition.
    while ! [[ -d "$input/k_p1" && $(find "$input" -type f -name 'rep_?????.rds' | wc -l) -eq 30000 ]]; do
      if ! systemctl --user is-active --quiet forestsearch-learner-table1-v01.service; then
        echo 'The trial service is inactive and final checkpoints are incomplete.' >&2
        exit 1
      fi
      sleep 60
    done
    edition=final
    ;;
  final) ;;
  checkpoint)
    through=${1:?Specify the last ID to include at every gap}
    shift
    if [[ ! "$through" =~ ^[1-9][0-9]{0,3}$ ]]; then exit 2; fi
    destination="$study/checkpoint_v01"
    aggregate_args=(--preview "--through=$through")
    ;;
  *) echo 'Choose final, wait-final or checkpoint N.' >&2; exit 2 ;;
esac
if [[ $# -gt 1 || ( $# -eq 1 && "$1" != --downloads ) ]]; then exit 2; fi
# Always reconstruct in scratch before publishing; existing versioned results
# may be reused if all source records and numerical summaries match byte for byte.
scratch=$(mktemp -d -t forestsearch-table1-export-XXXXXXXX)
trap 'rm -rf -- "$scratch"' EXIT
Rscript --vanilla "$study/aggregate.R" "${aggregate_args[@]}" "$input" "$scratch"
Rscript --vanilla "$study/check_results.R" "$scratch" | sed 's/[[:blank:]]*$//' | tee "$scratch/results/verification.txt"
mkdir -p "$destination/results"
for path in "$scratch"/*.qmd "$scratch"/results/*; do
  relative=${path#"$scratch/"}
  if [[ -e "$destination/$relative" ]]; then
    cmp "$path" "$destination/$relative"
  else
    cp --no-clobber "$path" "$destination/$relative"
    cmp "$path" "$destination/$relative"
  fi
done
python3 "$study/build_report.py" --edition "$edition" --input "$destination" \
  --output-dir "$destination" --date "$date_label" --version "$version"
suffix=""
if [[ "$edition" == checkpoint ]]; then suffix="_checkpoint"; fi
qmd="$destination/REPORT_DINA_GRF_Table1${suffix}_${date_label}_v${version}.qmd"
python3 "$study/publish.py" "$qmd" "$@"
