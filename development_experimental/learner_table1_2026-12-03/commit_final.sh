#!/usr/bin/env bash
# Optional final step after a successful "finish.sh final --downloads".
set -euo pipefail
export LC_ALL=C.UTF-8 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo="$HOME/Documents/GitHub/forestsearch"
study=development_experimental/learner_table1_2026-12-03
report=REPORT_DINA_GRF_Table1_2026-12-03_v01
die() { echo "$*" >&2; exit 1; }
check_checkout() {
  [[ "$(git rev-parse --show-toplevel)" == "$repo" && "$(git branch --show-current)" == experimental/mr-development ]] ||
    die 'Expected the forestsearch checkout on experimental/mr-development.'
}
[[ $# -eq 0 ]] || die "Usage: bash $study/commit_final.sh"
check_checkout
cd "$repo"
paths=("$study"/table_{grf,dina}.qmd "$study/$report".{qmd,pdf,zip}
       "$study/results"/{selection,availability,nonreturns,summary}.csv
       "$study/results/production_records.rds" "$study/results/verification.txt")
check_index() {
  local p
  for p in "${paths[@]}"; do
    [[ -s "$p" && -f "$p" && ! -L "$p" ]] || die "Missing or unexpected deliverable: $p"
    [[ -z "$(git ls-files --unmerged -- "$p")" ]] || die "Unresolved index entry: $p"
    if ! git diff --cached --quiet -- "$p"; then
      git ls-files --error-unmatch -- "$p" >/dev/null 2>&1 && git diff --quiet -- "$p" ||
        die "Staged version differs from the verified working file: $p"
    fi
    if git cat-file -e "HEAD:$p" 2>/dev/null; then
      git diff --quiet HEAD -- "$p" || die "Existing committed edition differs: $p"
    fi
  done
}
check_index
scratch=$(mktemp -d -t forestsearch-table1-commit-XXXXXXXX)
trap 'rm -f -- "$scratch/sha256" "$scratch/verification.txt" "$scratch/$report.qmd"; rmdir -- "$scratch"' EXIT
sha256sum "${paths[@]}" >"$scratch/sha256"

# This independent reconstruction enforces 10,000 paired trial IDs per gap
# for production_records.rds and verifies the exact fragment cells and counts.
Rscript --vanilla "$study/check_results.R" "$study" | sed 's/[[:blank:]]*$//' >"$scratch/verification.txt"
cmp "$scratch/verification.txt" "$study/results/verification.txt"
python3 "$study/build_report.py" --edition final --input "$study" --output-dir "$scratch" --date 2026-12-03 --version 1
cmp "$scratch/$report.qmd" "$study/$report.qmd"
# With all three checked present, the publisher verifies the rendered PDF and
# exact archive membership and contents against this checkout.
python3 "$study/publish.py" "$study/$report.qmd"
for directory in "$HOME/Downloads" "$HOME/Downloads/mr_parallel"; do
  for file in "$report".{qmd,pdf,zip}; do cmp "$study/$file" "$directory/$file"; done
done
sha256sum --check "$scratch/sha256"
check_checkout
check_index
git add -- "${paths[@]}"
git diff --cached --check -- "${paths[@]}"
git diff --cached --no-ext-diff --stat -- "${paths[@]}"
git --no-pager diff --cached --no-ext-diff -- "${paths[@]}"
if git diff --cached --quiet -- "${paths[@]}"; then
  echo "Final results are already committed at $(git log -1 --format=%H -- "${paths[@]}")."
  exit 0
fi
# Limit the commit to the independently verified paths even if unrelated
# changes were already staged. Confirm they still contain the verified bytes.
check_checkout
sha256sum --check "$scratch/sha256"
git diff --quiet -- "${paths[@]}" || die 'Final results changed after staging.'
git commit --only -m "Report final paired GRF and DINA Table 1 results" -- "${paths[@]}"
git diff --quiet HEAD -- "${paths[@]}" || die 'The working files differ from the final commit.'
git show --stat --oneline -1
