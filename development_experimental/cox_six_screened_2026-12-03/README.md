# Six-candidate screened Cox comparison

Start with REPORT_six_candidate_Cox_comparison.pdf. Its editable QMD renders from the files alongside it. The supplement prints all complement endpoints, distances and coverage summaries. The full-precision files under results/ cover both targets and all six procedures. manuscript_text.qmd and main_table.qmd are standalone inserts for editorial review.

## Reproduce from saved results

From this study folder with R, data.table, Python, NumPy, SciPy, pandas, matplotlib, Quarto and LaTeX installed, run:

```sh
bash render_saved.sh
```

This scores the packed clinical records and frozen numerical integration records and renders both PDFs. The compact clinical_records.rds contains every original per-dataset output including joint estimated covariance, observed MR terms and variance sources. clinical_trials.csv includes nonselection, warnings, errors and timings; h uses 0–5 for g1–g6 and −1 for none. Interval and diagnostic exports use the same keys. Transition tables use 1–6 and none. metrics.csv reports the number available, total (covered count for a coverage indicator), mean and SE by study, gap, target and method. For each gap, selection.csv gives unconditional probabilities and conditional mean size. paired.csv gives ordinary minus IJ on their common reportable cases. resolution.csv gives matched differences on the same Gaussian outer states. Fractions in these files have range 0–1; main_table.csv scales probability and SE to percentage points. complement_table.csv retains fractions and full precision.

## Regenerate independent components

Use the canonical forestsearch checkout at the study commit. From the repository root run `bash development_experimental/cox_six_screened_2026-12-03/run.sh /absolute/checkpoint_directory`. The launcher preserves completed checkpoints and verifies source hashes before resuming. It requests up to 76 workers as in production. For the separate Gaussian benchmark, from the study folder run:

```sh
python3 code/population.py results
bash code/gaussian.sh results gaussian_records
OPENBLAS_NUM_THREADS=1 python3 code/reference_checks.py results gaussian_records results
```

Set SIX_GAUSS_JOBS and SIX_GAUSS_THREADS for smaller hosts. A Gaussian run skips validated completed scramble filenames; choose a fresh bank directory to regenerate them. To score new fitted trial checkpoints run `Rscript code/export.R /absolute/checkpoint_directory results` before rendering. The package's native R code is a dependency; the review ZIP also includes the four experimental helper sources, the monitor and the integrity test as provenance. Raw 400-by-bank subject multipliers are deterministically regenerated from streams. The flat clinical and Gaussian records suffice for reanalysis.

## Scope

This campaign studies six fixed, overlapping subgroups, screening, and induced complements on the log-hazard-ratio scale. All selections use the stated Gaussian consistency rule. The reference uses the fixed-design population covariance; the clinical procedure uses each dataset's fitted fixed-design covariance. See provenance/ and configuration.json for software, concurrency, baseline and validation records.

The separate Gaussian jobs have per-scramble times in provenance/gaussian_runtime.json. Peak practical memory is the sampled sum of proportional resident memory across the R process tree; summing RSS double-counts shared pages. All reported practical denominators were cross-checked against saved complete trials. The native fit suppresses internal Cox warnings. Freely propagated warnings are recorded in the trial table.
