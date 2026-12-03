# Cox coverage evaluation

From the forestsearch root, run or resume with `bash development_experimental/cox_mr_coverage_2026-12-03/run.sh`. The default checkpoint home is `~/Downloads/mr_parallel/cox_mr_coverage_2026-12-03/campaign/`. An explicit directory is accepted as the first argument. A run lock protects concurrent invocations. A new monitored session skips atomically recorded trial attempts and checks source/configuration hashes. Each checkpoint contains the observed-data analysis or its error. Missing fork outputs remain pending for resume.

The design and subject-level generator follow the previous fixed-candidate Cox campaign. Use design order tie, close, separated within each trial index. L’Ecuyer-CMRG streams 601–3600 follow the historical 600 streams. Each trial has dedicated data and multiplier substreams. Inference accepts only the observed clinical data, candidate memberships, analysis specification and random inputs. The truth file in the previous campaign is read only during scoring.

To rebuild tables after completion, run `Rscript development_experimental/cox_mr_coverage_2026-12-03/summarize.R RUN_DIRECTORY RESULTS_DIRECTORY` and render the report beside the results directory with `quarto render REPORT_Cox_MR_coverage_evaluation.qmd --to pdf`. The report and results directory in the delivery folder already have this layout.
