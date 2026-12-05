#' Experimental calibrated inference for forest search, DINA and GRF
#'
#' Analyze new trial data with forest search, DINA or GRF. A compatible saved
#' DINA or GRF fit also supports fixed-draw calibration and a separate
#' numerical precision workflow. Inference keeps the fitted identifier and
#' realized candidate family fixed and replays selection within that family.
#'
#' @name mr_exp_forestsearch_ci
#' @aliases mr_exp_application_precision mr_exp_assess_interval
#' @usage
#' mr_exp_forestsearch_ci(df.analysis, ..., mr_inference_args = list(),
#'   calibration = list(), parallel_args = NULL)
#'
#' mr_exp_application_precision(fit, checkpoint_dir, workers = 1L,
#'   master_seed = 20261204L, stream_group = 1L, requested_interval = "lower")
#'
#' mr_exp_assess_interval(chains, requested_interval = "lower", final_intervals = NULL)
#' @param df.analysis A data frame for [forestsearch()] or an existing compatible
#'   DINA or GRF `forestsearch` fit. For a previously calibrated DINA or GRF
#'   result, pass its `analysis`. Forest-search calibration requires new data.
#' @param ... Named native `forestsearch()` options for a new data analysis,
#'   including `subgroup_method = "consistency"` with `sg_focus = "maxeffCons"`,
#'   `subgroup_method = "dina"`, or `subgroup_method = "grf"`.
#'   A saved fit fixes these options.
#' @param mr_inference_args Native MR controls. When the saved fit already has
#'   MR, leave this empty. On an eligible fit lacking MR, a nonempty list
#'   explicitly requests its addition. New data calls default to Gaussian
#'   multipliers and include the induced complement.
#' @param calibration Controls include `outer_draws`, `inner_draws` (both default
#'   to 500), `seed` (default 1), and optionally `keep_winners`, `observed_bank`,
#'   `star` or `inner`. Banks are subject-by-draw matrices of Gaussian
#'   multipliers in native subject order. A supplied observed bank for a
#'   saved MR result must reproduce that result.
#' @param parallel_args Optional native parallel settings, for example
#'   `list(plan = "multisession", workers = 2L, show_message = FALSE)`.
#'   For new data, the native search receives these settings and the
#'   calibration uses them to distribute parents. For a saved fit, the settings
#'   apply only to calibration. Omitting this argument keeps the native search
#'   defaults and computes the calibration parents sequentially. The optional
#'   `batch_size` caps the number of parent columns per calibration job. Its
#'   native-search meaning is described in [forestsearch()].
#' @param fit A supported fitted DINA or GRF analysis with Gaussian native MR,
#'   or its calibrated result carrying the fitted clinical coordinates.
#' @param checkpoint_dir A writable directory dedicated to the fixed analysis
#'   and stream assignment. Pass the same path to resume a compatible run.
#' @param workers Number of concurrent diagnostic chains. Set numerical-library
#'   threads to one when using parallel workers.
#' @param master_seed Master seed for the independent complete chains.
#' @param stream_group Positive stream group for the fixed analysis.
#' @param requested_interval One of `"lower"`, `"upper"` or `"two-sided"` at 95%.
#'   Two-sided precision requires both endpoints to meet the criteria.
#' @param chains Saved diagnostic records with one row per fit, rung,
#'   repetition (1 through 8), target and method, including unavailable endpoints.
#'   Use `diagnostic_intervals` from a completed precision study.
#' @param final_intervals Optional saved repetition-9 reporting rows. Reuse
#'   requires a matching reporting rung. Reassessment never launches inference.
#' @details
#' The calibration entry point retains the observed native MR fit and evaluates
#' both calibrated methods within its realized family. For forest search,
#' supply new Cox HR data, `subgroup_method = "consistency"`,
#' `sg_focus = "maxeffCons"` and `consistency_method = "resample"`. Use
#' Gaussian MR with `ci_method = "ij"`, `ij_residual = "two_term"` and
#' `include_complement = TRUE`. Each calibration draw applies the native effect
#' and consistency thresholds in the original candidate order. The native
#' observed result supplies the MR and MR-IJ normal estimates and limits.
#'
#' Effect-ranked DINA and
#' effect-ranked GRF frontier analyses with verified Gaussian native replay
#' support calibrated ordinary and calibrated IJ, subject to target-specific
#' available roots and scales. Deferred adapter configurations return their
#' reasons alongside estimable native methods. The complement follows the
#' selected subgroup.
#'
#' One fixed-draw call computes both calibrated methods. Set the native
#' observed draw count with `mr_inference_args$draws` for new data. A saved MR
#' fit supplies its original observed result. Set the parent and shared inner
#' counts with `calibration$outer_draws` and `calibration$inner_draws`.
#' Workers return indexed parent calculations. The coordinator computes each
#' target's signed type-1 quantiles from its complete set of usable roots.
#' With parallel calibration, the `parallel_dispatch` attribute of
#' `result$calibration$states` records the initialized pool size and the
#' worker PID for each parent in order.
#'
#' For DINA and GRF, the precision entry point refreshes observed MR and IJ for each
#' observed bank, with independent parent and shared-inner substreams. The
#' observed/parent/inner ladder is 2000/500/500, 5000/1000/5000 and
#' 10000/4000/10000. Eight diagnostic chains measure the SD of one endpoint
#' and its mean paired refinement on the working scale. Each must be within
#' 0.05 times the fixed ordinary SE (absolute mean change). Calibrated ordinary
#' drives refinement for both targets. The independent ninth stream supplies
#' the reported result. These are empirical numerical precision criteria.
#' @return Calibration returns the native `analysis`, `members`, `subject_id`,
#'   working-scale `intervals`, `calibration` details and conditioning. The
#'   `available` column refers to the two-sided pair. Precision returns the
#'   original fit, numerical provenance, streams, diagnostic intervals,
#'   parent counts, endpoint precision, decision, `final_analysis` and
#'   `final_intervals`. Reassessment returns the requested endpoints,
#'   `endpoint_precision`, `interval_assessment`, decisions and any matching
#'   reporting rows. Use `requested_available` and `requested_precision_status`
#'   for the chosen request. Ratios use the log working scale in the numerical
#'   records. [mr_exp_summary()] presents saved estimates and bounds.
#' @examples
#' \dontrun{
#' # Single fixed-draw forest analysis from new Cox data.
#' forest <- mr_exp_forestsearch_ci(survival::gbsg,
#'   outcome.name = "rfstime", event.name = "status", treat.name = "hormon",
#'   id.name = "pid", confounders.name = c("er", "size"),
#'   subgroup_method = "consistency", sg_focus = "maxeffCons",
#'   consistency_method = "resample", hr.threshold = 1, hr.consistency = 1,
#'   pconsistency.threshold = 0.90, conf_force = "er <= 0",
#'   mr_inference_args = list(draws = 5000L, seed = 8316951L,
#'     multiplier = "gaussian", ci_method = "ij", ij_residual = "two_term",
#'     include_complement = TRUE),
#'   calibration = list(outer_draws = 1000L, inner_draws = 500L, seed = 8316951L),
#'   parallel_args = list(plan = "multisession", workers = 2L, show_message = FALSE))
#' mr_exp_summary(forest)
#'
#' fit <- readRDS("native-dina-fit.rds")
#' calibrated <- mr_exp_forestsearch_ci(fit, calibration = list(seed = 1L))
#' mr_exp_summary(calibrated)
#'
#' # One fixed-draw analysis of a saved DINA or effect-ranked frontier GRF fit.
#' pool <- list(plan = "multisession", workers = 2L, show_message = FALSE)
#' banks <- list(outer_draws = 1000L, inner_draws = 500L, seed = 8316951L)
#' result <- mr_exp_forestsearch_ci(fit, calibration = banks, parallel_args = pool)
#' result$intervals
#'
#' # Explicit computation, or continuation from verified checkpoints.
#' p <- mr_exp_application_precision(calibrated, "trial-precision",
#'   workers = 8L, requested_interval = "two-sided")
#' saveRDS(p, "trial-precision.rds")
#'
#' # Read-only in a later session.
#' p <- readRDS("trial-precision.rds")
#' a <- mr_exp_assess_interval(p$diagnostic_intervals, "upper", p$final_intervals)
#' mr_exp_summary(a, fits = list(analysis = p$original_fit))
#' }
#' @export mr_exp_forestsearch_ci
#' @export mr_exp_application_precision
#' @export mr_exp_assess_interval
#' @importFrom utils getFromNamespace
NULL
