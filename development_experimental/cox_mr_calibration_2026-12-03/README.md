# Cox MR calibration evaluation — 2026-12-03

This bounded experimental fitted-Cox pilot contains 600 patient-level datasets (200 each in tie, close, and separated designs) shared by all six interval procedures. DGM targets are attached after inference only for scoring.

## Reproduction

Regenerate the six-method tables from the compact core-run records without simulation, then render the report:

```sh
Rscript postprocess_cox_mr_calibration.R raw_run results
quarto render REPORT_Cox_MR_calibration_evaluation.qmd --to pdf
```

To rerun or resume the patient simulation, the complete atomic checkpoint directory is retained in the Downloads return folder. Run from the repository root with:

```sh
Rscript development_experimental/cox_mr_calibration_2026-12-03/run_cox_mr_calibration.R \
  --output=/home/larryleon/Downloads/mr_parallel/cox_mr_calibration_2026-12-03/raw_run \
  --replicates=200 --workers=2 --b1=96 --b2=64 --m=128 --sensitivity=true
```

The postprocessor computes the naive interval from saved observed estimates and ordinary SEs, and relabels the F1-calibrated procedure as `Nested MR calibrated IJ`; it generates no trials or multiplier draws. `run_cox_mr_calibration.R` records the five resampling-based methods and exact DGM settings in `campaign_config.json`. The sixth method is the deterministic same-trial extension specified in `six_method_analysis_spec.json`.

## Contents

- Report: `REPORT_Cox_MR_calibration_evaluation.qmd` and matching PDF.
- Experimental implementation: `../mr_exp/mr_exp_mr_calibration.R`.
- `run_cox_mr_calibration.R`: deterministic checkpointed patient simulation.
- `postprocess_cox_mr_calibration.R`: six-method tables generated from saved trial rows.
- `results/`: six-method trial rows, coverage/precision summaries, full paired comparisons, conditional winner summaries, selection/reselection rates, and observed/F1 IJ-source counts.
- `raw_run/`: compact pre-extension result inputs and stream map; full RDS checkpoints are stored in Downloads and excluded from Git and the compact ZIP.
- `validation/`: small implementation checks, software and timing records, and the source-integrity output.

No full bootstrap or Cox refit is run inside the multiplier layers. F2-level IJ source/fallback frequencies were not serialized by the experimental result object. Stage B was not run because the exact archived S4 generator, identifier-specific rules, and paired trial IDs 1--30 were unavailable within the authorized forestsearch checkout.
