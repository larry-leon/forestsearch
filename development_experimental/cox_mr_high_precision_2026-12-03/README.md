# High-precision fitted Cox MR timing pilot

The editable report renders from the supplied compact results. From this directory, run

```sh
quarto render REPORT_Cox_MR_high_precision_timing_pilot.qmd --to pdf
```

## Data and units

Each of the three designs contributes the original 30 paired datasets (fixed trial IDs 1–30). All coefficients and endpoints are on the log-hazard-ratio scale. Calibrated quantiles are studentized. The complement always follows the winning subgroup. Paired differences are high minus small bank. The timing and resource files use seconds and bytes except where the column specifies another unit. PSS apportions shared pages across processes. Peak measurements are sampled.

- `results/status.csv`, `timing.csv`, `timing_summary.csv`, `performance.json` and `resource_samples.csv` record worker IDs, failures, stage timing and process-tree utilization.
- `results/run_config.csv`, `resources.json`, `configuration.json` and `software.txt` record dimensions, machine limits, the previous design configuration, RNG and software.
- `results/paired_trial_results.csv` contains the five pairs of procedures for the subgroup and the complement, with both bank sizes' estimates, scales, limits, coverage indicators, and differences. `paired_change_summary.csv` summarizes each quantity within design, method and target.
- `results/paired_quantiles.csv` and `paired_quantile_summary.csv` compare the four calibrated quantiles. The small-bank values are recovered from their own saved endpoints and scale. High-bank inversion was checked against the quantiles recorded by the worker.
- `results/coverage_counts.csv` records scenario-specific availability, coverage and Monte Carlo SE. `sources.csv` records the observed variance source and first-level source counts.
- `validation/` records the all-90 original-bank replay and a full-inner-bank probe on tie trial 1. Diagnostic reruns use the same datasets and add no evaluation trials.

## Regeneration

Use the forestsearch checkout on `experimental/mr-development`. The required legacy package sources and previous campaign inputs belong to that checkout. The return ZIP includes the pilot scripts and a snapshot of the experimental helpers used. In the following commands, start at the repository root and choose a fresh scratch directory on a Linux machine with resources comparable to those in the report. Run the replay and probe before production.

```sh
pilot=development_experimental/cox_mr_high_precision_2026-12-03
prior=development_experimental/cox_mr_calibration_2026-12-03
scratch=$(mktemp -d)
python3 "$pilot/monitor.py" "$pilot/run_pilot.R" "$scratch/replay" replay
python3 "$pilot/monitor.py" "$pilot/run_pilot.R" "$scratch/probe" probe
python3 "$pilot/monitor.py" "$pilot/run_pilot.R" "$scratch/results" production
python3 "$pilot/summarize.py" "$scratch/results" "$prior"
```

The monitor sets BLAS/OpenMP limits before launching R and records process-tree metrics. Numerical inference uses the existing mapper and the previous campaign's saved RNG streams. Exact elapsed time, PIDs, hardware samples, and memory consumption vary across runs.
