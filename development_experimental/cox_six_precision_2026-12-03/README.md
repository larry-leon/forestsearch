# Six-candidate Cox precision extension

This study extends the frozen six-candidate screened trial analysis on the forestsearch experimental branch. The clinical specification, analysis code, banks, original trial records and Gaussian reference are those in the sibling cox_six_screened_2026-12-03 folder at f08d4dec31aebe535e83f65af611b0bc6a303711. The extension imports the original production generator and inference task from their hash-checked source. The two workers' limits are 76 dataset processes and one BLAS/OpenMP thread per process.

## Run or resume

From the forestsearch repository root, run

```bash
bash development_experimental/cox_six_precision_2026-12-03/run_all.sh
```

The default work directory is ~/Downloads/mr_parallel/cox_six_precision_2026-12-03/campaign. An absolute work directory can be passed as the first argument. Per-trial checkpoints are atomic. Valid statistical failures are completed attempts. The dispatch ledger identifies exact-stream retries after interruptions. Invalid checkpoint files are quarantined and a second infrastructure failure stops the affected batch. The full 5,000-per-gap summary, its checksum manifest and rendered documents are saved before extending through 10,000 per gap.

## Trials and records

Stream indices 1–3000 refer to the frozen original campaign, indices 3001–3006 were used exclusively for preflight, and indices 3007–30006 supply the 27,000 additional datasets. Gaps are interleaved. The gap-specific labels are 1–1000 and 1003–10002. The seed is 12120361 (L’Ecuyer-CMRG). Generation uses the assigned stream and the three analysis banks use its successive substreams. Each packed extension RDS retains the original data structure, including fitted covariance, errors, selection, both target-specific two-term MR and IJ results, interval endpoints and transition counts. The source manifest and packed-record manifests identify the exact inputs. Use both the stream index and the source field in trials.csv.gz for provenance.

## Re-score an archived milestone

From this checkout run the following with the desired milestone and a fresh output directory. These steps read saved records only.

```bash
study=development_experimental/cox_six_precision_2026-12-03
base=development_experimental/cox_six_screened_2026-12-03
run="$HOME/Downloads/mr_parallel/cox_six_precision_2026-12-03/campaign"
n=10000
out=$(mktemp -d)
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript --vanilla "$study/export.R" "$run" "$base" "$n" "$out"
python3 "$study/score.py" "$base" "$out" "$n"
python3 "$study/report.py" "$out" "$n" --baseline "$base"
quarto render "$out/REPORT_cox_six_precision_${n}_per_gap_2026-12-03_v01.qmd" --to pdf --no-execute
```

For a stand-alone return ZIP, use its reproduce.sh script. The full trial-level interval and diagnostic CSV exports can be regenerated from the lossless packed records. The ZIP retains each extension block once, together with the original 3,000-record file.

## Reading the tables

Each milestone includes its own report and the two target-specific supplements. The main table uses the frozen ideal-Gaussian reference / fitted-Cox notation. Full-precision summaries use fractions for coverage and tail probabilities. The main-table CSV uses percent for probability rows. metrics.csv gives mean, SE, available denominator and sum (covered or failed count for binary outcomes). paired.csv uses within-trial ordinary-minus-IJ differences on common available observations and records discordant counts separately. all_methods_common.csv is restricted to trials with all six complete intervals. availability.csv distinguishes analyzed, identified and interval-available trials. variance_sources.csv gives observed and first-layer variance sources and both target-specific usable-draw counts. transitions.csv counts inner child identities at each parent winner. Trial-level h in the CSV uses 0–5 for g1–g6, −1 for nonselection and a missing value for analysis failure. Transition tables label candidates 1–6.
