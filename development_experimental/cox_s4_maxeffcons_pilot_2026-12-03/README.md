# S4 maxeffCons preflight

The observed identifier, paired family diagnostic and scoring checks are complete for reserved trial 1. The 20-trial six-procedure evaluation awaits the event-family decision in the report. Trial 1 remains one of the 20, even after reuse for checks. The canonical clinical code is in `development_experimental/mr_exp/mr_exp_forest_identifier.R`. Use `mr_exp_forest_observed()` for the event-eligible observed Cox search. For positive event minima the experimental interval interface requires an explicit replay convention. Its `event_replay="condition_on_observed"` option is tested on a small fixture. It has not been used to generate pilot intervals.

## Reproduce the checks

Run from the root of forestsearch on the experimental branch using the local package. The commands below reproduce preflight checks only. The archived historical release is e3479b82. The design and score functions used here are present unchanged in the validated parent d5e4dd0d.

```bash
s=development_experimental/cox_s4_maxeffcons_pilot_2026-12-03
scratch=$(mktemp -d)
mkdir -p "$scratch/results"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript --vanilla "$s/prepare.R" "$scratch/run"
Rscript --vanilla "$s/check_trial.R" "$scratch/run" "$s" "$scratch/results"
Rscript --vanilla "$s/check_gate.R" "$scratch/run" "$s" "$scratch/results"
Rscript --vanilla "$s/score_check.R" "$scratch/run" "$scratch/results"
Rscript --vanilla development_experimental/cox_mr_unequal_2026-12-03/test_forest_identifier.R
Rscript --vanilla "$s/test_event_interface.R"
Rscript --vanilla development_experimental/tests/test_source_integrity.R
python3 "$s/reference.py" "$HOME/Downloads/mr_parallel/S4_original_simulation_inputs.zip" "$scratch/reference"
(cd "$s" && quarto render REPORT_S4_maxeffCons_preflight.qmd --to pdf --no-execute)
```

The saved 500-row trial input contains only the observed columns and avoids regenerating ID 1 on continuation. Copy `results/trial_01.rds` into a generated run directory before `check_trial.R` to use it. The large superpopulation and evaluation frame can be recovered by the deterministic preparation script. The Downloads working copy retains both under `generator_cache/`, outside the compact ZIP.

## Inputs and records

- The revised batch generator is `quarto/simulations/gbsg_020/sim_fs_maxeffCons_fb_mr_m1_h10_knoise0_n500_batch_1_50.qmd` (blob d9446e929bcaf0ebf1b65496a614302b9bcee1ba). Its combine blob is 52de6afa4b4fe232f1d2631d9fafa1c5c57aa193. The release comparison is in `dev/reports/REPORT_rev1_rerun_check_0.5.0_2026-11-12.md`.
- `reference/reference_identity.json` records the supplied archive and focal source identities. The pre-existing local August result is byte-identical to the transfer's manuscript payload. The external archive stayed in Downloads. Its older driver uses a 25,000-subject superpopulation. The revised driver uses 100,000.
- `results/id01_family.csv` records baseline-admissible rules, cut values, sizes and observed event counts. `id01_observed.csv` and `id01_gate_probe.csv` give the observed identification and paired diagnostic. `id01_scoring.csv` and `scoring_precision.csv` retain full-precision working-model coefficients, complement results and scoring precision checks. `pilot_status.csv` distinguishes reserved, generated and pilot-evaluated IDs.
