# Experimental multiplier resampling

The authoritative development branch is `forestsearch:experimental/mr-development`. The finite-bank and ordinary-scale numerical checkpoint is `3d631f6dfe0a4d4e7a69259f5f9516a840989f2e`. The 3,000-dataset Cox campaign ran at implementation commit `bfa2d18715446aa188643fb21ec2cc298cb3682a`. Its [coverage report](cox_mr_coverage_2026-12-03/REPORT_Cox_MR_coverage_evaluation.pdf), [aggregate records](cox_mr_coverage_2026-12-03/results/) and [reproduction instructions](cox_mr_coverage_2026-12-03/README.md) are maintained here. The dated studies and drivers are checkout resources. The installed package supports fixed-draw calibration for forest search, DINA and GRF.

## Analyze an observed trial

From the repository root, load the local package and the four experimental files. Supply subject-level data, two named fixed candidate index sets, and a native model specification. For a Cox trial with treatment A, time and event, a minimal call is

```r
pkgload::load_all(".", quiet=TRUE)
for (f in c("mr_exp_parallel", "mr_exp_mr_calibration", "mr_exp_blocked_calibration", "mr_exp_analyze"))
  source(file.path("development_experimental/mr_exp", paste0(f, ".R")))
spec <- list(outcome_type="survival", effect_measure="HR", treat.name="A",
             outcome.name="time", event.name="event", adverse_outcome=TRUE)
candidates <- list(g1=which(trial$x1==1), g2=which(trial$x2==1))
analysis <- mr_exp_analyze(trial, candidates, spec, seed=20261203L)
analysis$intervals
```

`mode="joint"` returns naive robust Wald, simultaneous, MR-shifted simultaneous, original normal-critical two-term MR–IJ, blocked calibrated IJ and ordinary robust-SE calibrated MR. Each has separate lower, upper and two-sided limits for the winner and its complement. `mode="ordinary"` returns just ordinary-calibrated limits and skips IJ arithmetic. Optional explicit subject-by-draw banks permit paired analysis. The result retains fitted effects, the joint covariance, observed two-term corrections and scales, calibration quantiles, selection counts and variance sources. Each perturbed state uses its own reselected identity and immediate-parent coefficient. Ordinary studentization uses the influence norm of that coordinate.

## Implementation map

| File under mr_exp/ | Maintained role |
|---|---|
| mr_exp_analyze.R | `mr_exp_analyze()` coordinates joint or ordinary-only observed-data inference. |
| mr_exp_mr_calibration.R | `mr_exp_mr_calibration_fit()` uses the package GLM/Cox influence pieces. `mr_exp_mr_calibration_observed()` calls the native two-term MR and IJ with its established fallback. `mr_exp_mr_calibration_simultaneous()` and `mr_exp_mr_calibration_interval_rows()` implement the four-coordinate simultaneous family and original endpoints. `mr_exp_mr_calibration_state_bank()` is the scalar conformance reference. |
| mr_exp_blocked_calibration.R | `mr_exp_block_ij()` batches exact masked finite-bank covariances. `mr_exp_calibration_bank()` shares the MR numerator. `mr_exp_ordinary_quantiles()` and `mr_exp_ordinary_limits()` implement robust-SE calibration. |
| mr_exp_parallel.R | `mr_exp_map_datasets()` and `mr_exp_make_rng_streams()` give deterministic, ordered Linux dataset workers. |

The integrated clinical path supports two fixed overlapping candidates, unscreened maximum fitted effect, and induced complements. The blocked arithmetic accepts arbitrary candidate counts and column-specific masks. Targeted tests include a three-candidate selection gate, differing usable sets, Cox robust variance and logistic HC3. A separate fixed-grid forest-search entry point now replays the closed-form consistency screen. Its supported settings, boundary differences, Cox/logistic tests and remaining requirements for S4, GRF and DINA are documented in the [identifier status](cox_mr_unequal_2026-12-03/IDENTIFIER_STATUS.md). See `mr_accelerated_calibration_2026-12-03/validate.R` and its saved results. Historical one-term and iterated investigations are inactive. The scalar two-term reference remains available for conformance.

## Installed calibrated CIs for forest search, DINA and GRF

Load the installed experimental package from any working directory. Pass trial data and the native named `forestsearch()` arguments to `mr_exp_forestsearch_ci()`. Forest search uses `subgroup_method = "consistency"` and `sg_focus = "maxeffCons"` for a new Cox HR analysis. DINA and GRF also support a compatible saved native fit with Gaussian MR.

```r
library(forestsearch)
result <- mr_exp_forestsearch_ci(fit)
mr_exp_summary(result)
result$intervals
```

The interval table is on the coefficient scale (e.g. log HR). Each row identifies the target, method, estimate, one- and two-sided 95% endpoints, two-sided availability and any reason. The two calibrated methods also report finite root counts. Use `result$subject_id[result$members$complement]` for the subjects outside the selected subgroup. The full native analysis, including optional native field output, is in `result$analysis`.

On a new data call the wrapper enables Gaussian MR and the induced complement by default. Supply `mr_inference_args` as in the native API and `calibration = list(outer_draws = 500L, inner_draws = 500L, seed = 1L)` to control the new banks. On an eligible saved fit originally made without MR, supply a nonempty `mr_inference_args` list to request native MR explicitly. Saved MR fits use their original options. The integration calibrates the native MR estimator conditional on the realized learner family. Full discovery replay has its own entry points below. The [runnable examples](learner_ci_2026-12-03/examples.R) and [versioned report](learner_ci_2026-12-03/REPORT_DINA_GRF_native_CI_integration_2026-12-03_v01.qmd) cover support, numerical checks and deferrals.

### One fixed-draw calibration with parallel parents

For a saved DINA fit or a saved clinical-effect-ranked frontier GRF fit, pass the pool to the installed package entry point. Either call below returns calibrated ordinary and calibrated IJ for the same parent and shared inner banks.

```r
pool <- list(plan = "multisession", workers = 2L, show_message = FALSE)
draws <- list(outer_draws = 1000L, inner_draws = 500L, seed = 8316951L)
dina <- forestsearch::mr_exp_forestsearch_ci(dina_fit, calibration = draws, parallel_args = pool)
grf <- forestsearch::mr_exp_forestsearch_ci(grf_fit, calibration = draws, parallel_args = pool)
```

The saved fit supplies its observed native MR result. For a new data call, pass the same `parallel_args` alongside the ordinary native arguments and specify the observed count in `mr_inference_args$draws`. The search and calibration stages use the supplied settings in turn. With `parallel_args` omitted, calibration is sequential.

For a new Cox forest search, request resample consistency screening and Gaussian two-term IJ with the induced complement. The package captures the native ordered MR family during the search and reapplies its effect and consistency thresholds for each perturbed selection. A saved forest fit alone does not carry all of this state.

```r
forest <- forestsearch::mr_exp_forestsearch_ci(
  survival::gbsg, outcome.name = "rfstime", event.name = "status",
  treat.name = "hormon", id.name = "pid", confounders.name = c("er", "size"),
  subgroup_method = "consistency", sg_focus = "maxeffCons",
  consistency_method = "resample", hr.threshold = 1, hr.consistency = 1,
  pconsistency.threshold = 0.90, conf_force = "er <= 0",
  mr_inference_args = list(draws = 5000L, seed = 8316951L,
    multiplier = "gaussian", ci_method = "ij", ij_residual = "two_term",
    include_complement = TRUE),
  calibration = draws, parallel_args = pool)
mr_exp_summary(forest)
```

All three calls return working-scale endpoints in `$intervals`. For a parallel call, `attr(forest$calibration$states, "parallel_dispatch")` records the initialized pool size and the worker PID assigned to each parent. The [three-method GBSG application](learner_ci_2026-12-03/three_method_installed_ci/) includes runnable installed-package examples and the fixed-draw settings used for the reported intervals.

### Numerical precision on a fitted DINA or GRF analysis

Call the exported `mr_exp_application_precision(fit, checkpoint_dir, workers, requested_interval = "two-sided")` to assess both ends of the reported interval on the native coefficient scale. Use `"lower"` (the default) or `"upper"` for a one-sided bound. Calibrated ordinary precision for both targets drives refinement. Inspect `endpoint_precision` for single-endpoint SDs and paired changes and `final_intervals` for the independent result, requested availability and precision status. Use `mr_exp_assess_interval()` to reassess saved chains. The [installed-package report](learner_ci_2026-12-03/package_api_2026-12-04/REPORT_DINA_GRF_package_API_2026-12-04_v01.qmd) gives the installation, inference and read-only inspection commands.

## Learned-identifier replay

The [v02 joint replay report](joint_replay_2026-12-03/REPORT_DINA_GRF_joint_replay_2026-12-03_v02.qmd) covers the Cox DINA and GRF extensions. The [v01 report](joint_replay_2026-12-03/REPORT_DINA_GRF_joint_replay_2026-12-03_v01.qmd) covers the initial joint engine and parametric Gaussian and binomial DINA fits.

After the calibration helpers above, source `mr_exp/mr_exp_forest_identifier.R`, `mr_exp/mr_exp_learner_fit.R`, and the desired `mr_exp/mr_exp_dina_replay.R` or `mr_exp/mr_exp_grf_replay.R`. For Cox DINA, also source `mr_exp/mr_exp_dina_cox_replay.R` and specify `dina_args = list(cens_type = "unknown", n_folds = 2L, seed = 87L, select_statistic = "effect")`. The seed fixes the fold assignment. The GRF collector supports discovery contributions for balanced randomized binary and continuous outcomes with one two-level baseline variable if the native nuisance splits satisfy its regularity checks. Other GRF configurations, including survival, retain their observed selection and a reason for unavailable calibration.

Use `mr_exp_dina_collect()` or `mr_exp_grf_collect()` to inspect the baseline family, observed selection and `contribution_status`. With available contributions, call `mr_exp_learner_replay(collected, observed_bank, star, inner)`. Each bank has one row per subject in the collector's ID order. Inspect `availability` for each method's finite endpoints and target-specific calibration root counts. The [extension checks](joint_replay_2026-12-03/run_extension_checks.sh) and [original checks](joint_replay_2026-12-03/run_checks.sh) provide executable examples.

## Campaign and records

The [unequal-size Cox study](cox_mr_unequal_2026-12-03/README.md) uses 1,000 trials at each of five population contrast gaps. The [report](cox_mr_unequal_2026-12-03/REPORT_Cox_MR_unequal_candidates.pdf) and [numerical records](cox_mr_unequal_2026-12-03/results/) cover both reporting targets. Its production implementation is pinned to `467556d8`.

Run or resume the fixed 3,000-dataset campaign with `bash development_experimental/cox_mr_coverage_2026-12-03/run.sh` from the repository root. Each trial is checkpointed atomically. The default is 90 dataset workers and one BLAS/OpenMP thread per worker. See the campaign README for scoring and rendering. Historical drivers and their saved numerical records remain in their dated directories. The frozen package-source baseline and verification script are in `tests/`. Run `Rscript development_experimental/tests/test_source_integrity.R` to check it.

The [revised S4 preflight](cox_s4_maxeffcons_pilot_2026-12-03/README.md) records the updated maxeffCons preprocessing, observed event-minimum interface and selected-region scoring checks. The historical MR reconstruction omits the observed event minima. The [decision report](cox_s4_maxeffcons_pilot_2026-12-03/REPORT_S4_maxeffCons_preflight.pdf) quantifies the resulting change on historical trial 1. Production pilot intervals await a family convention.
