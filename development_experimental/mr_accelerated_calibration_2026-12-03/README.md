# Exact finite-bank acceleration and ordinary robust-SE MR calibration

The Quarto report renders using the adjacent results and validation folders. The three timing maps use 90 distinct original Cox datasets per pass. Each dataset uses the same observed, inner and first-level banks as its counterpart in the previous high-precision pilot. The seven method records per target include separate original and blocked IJ calibration entries for numerical comparison.

## Reproduce from the experimental forestsearch repository root

Use a fresh scratch directory. The benchmark uses 90 simultaneous Unix fork workers in each production pass. The three passes run sequentially. Each pass saves one uncompressed state record per dataset for subsequent comparisons. The compact results retain maximum discrepancies per trial and target, all quantiles, endpoint records, timings and denominators. The shared-input fixtures come from the supplied reconciliation ZIP. They are also included under fixtures in the Downloads return package. The validation scripts need R packages forestsearch (loaded from this local source via pkgload), survival, sandwich, and jsonlite. The monitor and summary scripts use Python psutil and pandas.

```sh
p=development_experimental/mr_accelerated_calibration_2026-12-03
prev=development_experimental/cox_mr_high_precision_2026-12-03
scratch=$(mktemp -d)
mkdir -p "$scratch/validation"
unzip -q ~/Downloads/MR_three_source_reconciliation_2026-12-03.zip -d "$scratch"
fixture="$scratch/reconciliation_2026-12-03"
(cd "$fixture" && sha256sum -c MANIFEST.sha256)
Rscript --vanilla "$fixture/native_R_replay.R" "$fixture"
Rscript --vanilla "$p/validate.R" "$fixture" "$scratch/validation"
for mode in original blocked ordinary
do
  python3 "$prev/monitor.py" "$p/run.R" "$scratch/$mode" "$mode"
done
Rscript --vanilla "$p/collect.R" "$scratch" "$scratch/results"
python3 "$p/performance.py" "$scratch" "$scratch/results"
Rscript --vanilla development_experimental/tests/test_source_integrity.R
```

To render from the delivered tables, run `quarto render REPORT_MR_accelerated_calibration_pilot.qmd --to pdf` in the report directory. To render from an independent replay, place its results and validation folders beside the Quarto file.

## Data dictionary

- `results/scenario_summary.csv` contains means of within-trial estimand-scale quantities, signed distances for both one- and two-sided endpoints, and five distinct coverage indicators with numerators, denominators and binomial Monte Carlo SEs.
- `results/per_trial_intervals.csv` contains the corresponding individual records. Target truth is joined from the previously scored high-precision records after verifying the winning identity.
- `results/conformance.csv` contains maximum absolute differences within each trial and target. `trial_diagnostics.csv` includes quantiles, winner, reselection counts, and IJ source counts.
- `results/performance.csv` and the three mode subdirectories retain process-tree samples, limits, timing observations, failure records and run dimensions. Small per-stage timings are subject to R timer resolution. Peak PSS is sampled.
- `frozen_configuration.json` and `software.txt` identify the analysis, archive, reusable inputs, thread settings and software. The experimental kernel takes a supplied selector at both levels. The production study uses unscreened maximal effect. Richer identifiers require their own aligned inputs, admission logic and reporting map.
