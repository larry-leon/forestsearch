# Unequal-size Cox candidates and experimental forest-search integration

The 5,000-trial study uses the canonical observed-data Cox entry point at implementation commit `467556d87f33932b2ee9f716132dae192d5d3ea0`. The statistical record is in `REPORT_Cox_MR_unequal_candidates.qmd` and its PDF. Results are stratified by the five true gaps and the two reporting targets. The separate screened-identifier conformance results and historical S4 findings are in `IDENTIFIER_STATUS.md`.

## Reproduce from the forestsearch root

Use the recorded R and Python environments in `provenance/software.txt`. Generation, clinical analysis, and scoring are separate. The simulation requires neither the S4 archives nor any other repository.

```bash
study=development_experimental/cox_mr_unequal_2026-12-03
old=development_experimental/cox_mr_coverage_2026-12-03
return_dir="$HOME/Downloads/mr_parallel/cox_mr_unequal_2026-12-03"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 "$study/design.py" "$old/configuration.json" /tmp/cox_unequal_design_check
diff "$study/design_validation.csv" /tmp/cox_unequal_design_check/design_validation.csv
Rscript --vanilla "$study/pilot.R"
Rscript --vanilla "$study/test_forest_identifier.R"
Rscript --vanilla development_experimental/tests/test_source_integrity.R
```

To run or resume the original campaign against an existing checkpoint directory, use `bash "$study/run.sh" "$return_dir/campaign"`. Each dataset uses its own L'Ecuyer stream. Bank identity, source hashes, RNG stream numbers, worker PIDs and failures are preserved. The runner skips all completed attempts. Select a fresh destination for an independent reproduction. A launch on a completed directory would create another session log and should be avoided.

To score without rerunning any trial, use the verified return folder or an extracted review ZIP with its `campaign/` and `results/` siblings. The scorer prefers the 5,000 native checkpoints when present. The packed lossless RDS gives the same outputs and ships in both Git and the ZIP.

```bash
replay=$(mktemp -d)
Rscript --vanilla "$study/summarize.R" "$return_dir/campaign" "$replay"
Rscript --vanilla "$study/design_check_results.R" "$replay" "$study"
(cd "$study" && quarto render REPORT_Cox_MR_unequal_candidates.qmd --to pdf)
```

The repository also contains the complete production monitoring record under `run_record/`. To score entirely from Git, use `"$study/run_record"` as the first scorer argument. Run `python3 "$study/check_outputs.py" "$replay"` for independent arithmetic checks on the exported summaries.

In the repository, the report reads the existing `results/` directory. In the delivered study folder, it uses the same relative paths. The PDF is generated exclusively from aggregate files. The root of the review folder includes source and PDF together, the design table, numerical results, provenance and the relevant experimental sources in their original relative paths. The review requires the local forestsearch checkout for package code and historical inputs.

## Numerical files

- `configuration.json`, `design.py`, `population_targets.csv`, `design_covariance.csv`, and `design_validation.csv` define the random membership, treatment, censoring, effects, planning sandwich and population working-model targets. `results/achieved_sampling_gaps.csv` checks the gap scale independently after the campaign.
- `results/full/inference_records.rds` is the lossless, ordered, truth-free collection of every native trial record. The full CSV exports contain intervals, fitted covariances, membership, reselection counts, usable counts and sources. They are available in the return ZIP and regenerate from the RDS.
- `results/coverage.csv` contains all endpoint counts, denominators, rates and MCSEs. `estimates.csv` contains estimates, bias, limits, widths and both sets of signed distances with MCSEs. `paired.csv` gives paired ordinary-minus-IJ comparisons, including discordant counts for coverage and tail failures.
- `results/selection_and_sources.csv`, `inner_reselection.csv`, `membership.csv`, `attempts.csv` and `runtime.csv` cover diagnostics and resource use. `verification.txt` records numerical integrity checks. The separate historical archive evidence can be reproduced using `Rscript --vanilla "$study/s4_records.R"` from the repository root.
