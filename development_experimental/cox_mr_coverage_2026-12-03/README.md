# Cox coverage for two fixed, overlapping subgroups

The campaign uses the maintained observed-data entry point in `../mr_exp/mr_exp_analyze.R`. It compares six confidence procedures at the subgroup chosen by maximum fitted treatment effect and at its induced complement. The three independent scenarios each contain 1,000 trials of 500 subjects. See [the report](REPORT_Cox_MR_coverage_evaluation.pdf) and its [editable source](REPORT_Cox_MR_coverage_evaluation.qmd).

## Generate or resume

From the forestsearch root on `experimental/mr-development` run

```sh
bash development_experimental/cox_mr_coverage_2026-12-03/run.sh
```

The default checkpoint home is `~/Downloads/mr_parallel/cox_mr_coverage_2026-12-03/campaign/`. Pass an explicit directory as the first argument for a separate reproduction. A process lock protects concurrent invocations. The runner checks the stored implementation and configuration hashes before skipping completed trial attempts. An attempted analysis error is recorded and retained. A missing worker output remains pending for resume. A completed run requires no further simulations.

The subject generator follows the previous fixed-candidate Cox design. In tie, close, separated order within each replicate, L’Ecuyer-CMRG streams 601–3600 follow the 600 used previously. Data, outer multipliers and seeds for the inner and native observed calculations are reproducible by trial. The standalone inference function receives observed clinical columns, memberships, the analysis specification and random inputs. Population targets are attached in the scoring script.

## Score and render saved results

From the repository root use

```sh
study=development_experimental/cox_mr_coverage_2026-12-03
record="$HOME/Downloads/mr_parallel/cox_mr_coverage_2026-12-03"
Rscript --vanilla "$study/summarize.R" "$record/campaign" "$study/results"
(cd "$study" && quarto render REPORT_Cox_MR_coverage_evaluation.qmd --to pdf)
```

With the review ZIP extracted, the same R command can run from its top-level directory using `campaign` and `results` as its two arguments. Render the top-level QMD there. The scoring script can read either the complete native checkpoints or their compact, lossless `results/full/inference_records.rds` copy. Live simulation additionally requires the forestsearch checkout at the documented implementation baseline, the installed R dependencies and Linux for the forked controller.

## Numerical records

- **coverage.csv** gives successes or tail failures, attempted and endpoint-specific available denominators, rates and binomial Monte Carlo SEs.
- **estimates.csv** gives paired-data averages of estimates, biases, one- and two-sided endpoints, widths and signed distances from each center, with MCSEs. **paired.csv** compares ordinary and IJ calibration on common trials.
- **selection_and_sources.csv** records observed and first-level winners, identity switches, Monte Carlo uncertainty, and counts of corrected IJ, raw IJ, Wald fallback and unavailable scales. **attempts.csv** distinguishes failure, warning, completion and elapsed time by scenario. **runtime.csv** summarizes the monitor logs.
- **results/full/** in the portable return holds unscored inference records, trial diagnostics, fitted four-by-four covariances and scored limits. The 3,000 individual atomic checkpoints are also available in the Downloads campaign directory. Only compact summaries are tracked in Git.
- **provenance/** records the software and source-integrity check. The return adds measured process-tree logs, source hashes, full revision identifiers and repository status. The protected package source remains at its original baseline. Production implementation commit: `bfa2d18715446aa188643fb21ec2cc298cb3682a`.
