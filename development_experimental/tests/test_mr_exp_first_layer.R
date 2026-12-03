#!/usr/bin/env Rscript
# Small observed-data first-layer MR/IJ check for GLM and Cox paths.

args <- commandArgs(trailingOnly = TRUE)
output_dir <- if (length(args)) args[[1L]] else tempdir()
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", script_arg[[1L]]))
repo_root <- normalizePath(file.path(dirname(script_path), "..", ".."))

if (!requireNamespace("pkgload", quietly = TRUE)) stop("pkgload is required")
pkgload::load_all(repo_root, quiet = TRUE)
source(file.path(repo_root, "development_experimental/mr_exp/mr_exp_parallel.R"),
       local = TRUE)
source(file.path(repo_root, "development_experimental/mr_exp/mr_exp_first_layer.R"),
       local = TRUE)

mr_exp_test_with_seed <- function(seed, code) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)
  force(code)
}

mr_exp_test_with_stream <- function(stream, code) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  assign(".Random.seed", stream, envir = .GlobalEnv)
  force(code)
}

mr_exp_test_make_task <- function(outcome, dataset_id, seed, outer_stream,
                                  inner_stream, n = 240L,
                                  B_star = 64L, B_inner = 256L) {
  dat <- mr_exp_test_with_seed(seed, {
    x1 <- stats::rnorm(n)
    x2 <- 0.35 * x1 + sqrt(1 - 0.35^2) * stats::rnorm(n)
    A <- stats::rbinom(n, 1L, 0.5)
    if (identical(outcome, "glm")) {
      pr <- stats::plogis(-1.1 + 0.45 * A + 0.18 * x1 - 0.12 * x2)
      Y <- stats::rbinom(n, 1L, pr)
      data <- data.frame(id = seq_len(n), A = A, Y = Y, x1 = x1, x2 = x2)
      spec <- list(outcome_type = "binary", effect_measure = "OR",
                   treat.name = "A", outcome.name = "Y", event.name = NULL,
                   offset.name = NULL, adjust_covariates = NULL,
                   adverse_outcome = TRUE)
    } else if (identical(outcome, "cox")) {
      rate <- 0.035 * exp(0.42 * A + 0.10 * x1)
      time <- stats::rexp(n, rate = rate)
      event <- stats::rbinom(n, 1L, 0.82)
      data <- data.frame(id = seq_len(n), A = A, time = time, event = event,
                         x1 = x1, x2 = x2)
      spec <- list(outcome_type = "survival", effect_measure = "HR",
                   treat.name = "A", outcome.name = "time", event.name = "event",
                   offset.name = NULL, adjust_covariates = NULL,
                   adverse_outcome = TRUE)
    } else stop("unknown test outcome")
    list(data = data, candidates = list(g1 = which(x1 > 0), g2 = which(x2 > 0)),
         spec = spec)
  })

  assemble <- utils::getFromNamespace(".fs_mr_assemble", "forestsearch")
  mult <- utils::getFromNamespace(".fs_mr_multipliers", "forestsearch")
  fitted <- assemble(dat$data, dat$candidates, dat$spec)
  selected <- dat$candidates[[which.max(fitted$beta_hat)]]
  xi_star <- mr_exp_test_with_stream(outer_stream,
    mult(n, B_star, "gaussian"))
  xi_inner <- mr_exp_test_with_stream(inner_stream,
    mult(n, B_inner, "gaussian"))
  c(dat, list(dataset_id = dataset_id, outcome = outcome,
              selected_members = selected, xi_star = xi_star,
              xi_inner = xi_inner, inner_stream = inner_stream))
}

streams <- mr_exp_make_rng_streams(8L, seed = 20261204L)
tasks <- list(
  glm_1 = mr_exp_test_make_task("glm", "glm_1", 331L, streams[[1L]], streams[[2L]]),
  glm_2 = mr_exp_test_make_task("glm", "glm_2", 332L, streams[[3L]], streams[[4L]]),
  cox_1 = mr_exp_test_make_task("cox", "cox_1", 441L, streams[[5L]], streams[[6L]]),
  cox_2 = mr_exp_test_make_task("cox", "cox_2", 442L, streams[[7L]], streams[[8L]]))

worker <- function(task) {
  mr_exp_first_layer_mr_ij(
    data = task$data, candidates = task$candidates, spec = task$spec,
    selected_members = task$selected_members,
    xi_star = task$xi_star, xi_inner = task$xi_inner)
}

serial <- mr_exp_map_datasets(tasks, worker, workers = 1L, seed = 802L)
parallel <- mr_exp_map_datasets(tasks, worker, workers = 2L, seed = 802L)
stopifnot(all(vapply(serial, `[[`, character(1), "status") == "ok"),
          all(vapply(parallel, `[[`, character(1), "status") == "ok"),
          identical(names(serial), names(parallel)))

parallel_rows <- lapply(seq_along(tasks), function(i) {
  a <- serial[[i]]$result
  b <- parallel[[i]]$result
  stopifnot(identical(a, b), identical(a$status, "ok"),
            all(a$draws$status == "ok"),
            nrow(a$draws) == ncol(tasks[[i]]$xi_star),
            all(is.finite(a$draws$T_star)),
            identical(a$summary$distributional_calibration, "not performed"))
  numeric_columns <- names(a$draws)[vapply(a$draws, is.numeric, logical(1))]
  maxdiff <- max(abs(as.matrix(a$draws[numeric_columns]) -
                     as.matrix(b$draws[numeric_columns])))
  data.frame(outcome = tasks[[i]]$outcome,
    dataset_id = tasks[[i]]$dataset_id,
    selected_at_parent = a$selected_parent_label,
    n_outer = a$summary$n_outer,
    n_outer_usable = a$summary$n_outer_usable,
    reselected_draws = sum(a$draws$selected_index != a$selected_parent_index),
    reselection_rate = a$summary$reselection_rate,
    mean_T_star = mean(a$draws$T_star),
    sd_T_star = stats::sd(a$draws$T_star),
    mean_selection_bias = mean(a$draws$selection_bias),
    mean_fixed_bias = mean(a$draws$fixed_bias),
    mean_ij_se = mean(a$draws$ij_se),
    selected_counts = paste(names(table(factor(a$draws$selected_label,
      levels = names(a$beta_parent)))),
      as.integer(table(factor(a$draws$selected_label,
        levels = names(a$beta_parent)))), sep = ":", collapse = ";"),
    ij_source_counts = paste(names(a$summary$ij_sources),
      as.integer(a$summary$ij_sources), sep = ":", collapse = ";"),
    max_serial_parallel_difference = maxdiff,
    all_result_fields_identical = identical(a, b),
    stringsAsFactors = FALSE)
})
parallel_results <- do.call(rbind, parallel_rows)
draw_records <- do.call(rbind, lapply(tasks, function(task) {
  z <- serial[[task$dataset_id]]$result$draws
  z$outcome <- task$outcome
  z$dataset_id <- task$dataset_id
  z[, c("outcome", "dataset_id", setdiff(names(z), c("outcome", "dataset_id"))),
    drop = FALSE]
}))

# Zero outer perturbation must reproduce the existing observed-data MR/IJ
# result when both use the identical independent inner multiplier bank.
fs_mr <- getExportedValue("forestsearch", "fs_mr_inference")
zero_rows <- lapply(tasks, function(task) {
  zero <- mr_exp_first_layer_mr_ij(
    data = task$data, candidates = task$candidates, spec = task$spec,
    selected_members = task$selected_members,
    xi_star = matrix(0, nrow(task$data), 1L), xi_inner = task$xi_inner)
  ref <- mr_exp_test_with_stream(task$inner_stream, fs_mr(
    df = task$data, candidates = task$candidates, spec = task$spec,
    selected_members = task$selected_members,
    admission = list(effect_floor = NULL, consistency = NULL),
    reselection = "maxeff", draws = ncol(task$xi_inner),
    multiplier = "gaussian", include_complement = FALSE,
    ci_method = "ij", ij_residual = "two_term", seed = NULL,
    return_reselection = TRUE))
  z <- zero$draws[1L, ]
  log_scale <- task$spec$effect_measure %in% c("OR", "RR", "IRR", "HR")
  to_working <- function(x) if (log_scale) log(x) else x
  diffs <- c(
    selection_bias = z$selection_bias - ref$selection_bias,
    fixed_bias = z$fixed_bias - ref$fixed_bias,
    mr_estimate = z$mr_estimate_working - to_working(ref$debiased$est),
    ij_variance = z$ij_variance_used - ref$debiased$var_ij,
    ij_se = z$ij_se - ref$debiased$se_ij,
    lower = to_working(ref$debiased$lower) -
      (z$mr_estimate_working - stats::qnorm(0.975) * z$ij_se),
    upper = to_working(ref$debiased$upper) -
      (z$mr_estimate_working + stats::qnorm(0.975) * z$ij_se))
  stopifnot(max(abs(diffs)) < 1e-10,
            identical(z$ij_source, ref$debiased$ij_source),
            identical(z$selected_label, ref$selected_label))
  data.frame(outcome = task$outcome, dataset_id = task$dataset_id,
    selected = z$selected_label,
    selection_bias_abs_diff = abs(diffs[["selection_bias"]]),
    fixed_bias_abs_diff = abs(diffs[["fixed_bias"]]),
    mr_estimate_working_abs_diff = abs(diffs[["mr_estimate"]]),
    ij_variance_abs_diff = abs(diffs[["ij_variance"]]),
    ij_se_abs_diff = abs(diffs[["ij_se"]]),
    lower_upper_max_abs_diff = max(abs(diffs[c("lower", "upper")])),
    ij_source = z$ij_source, all_checks_pass = TRUE,
    stringsAsFactors = FALSE)
})
zero_results <- do.call(rbind, zero_rows)

if (!any(parallel_results$reselected_draws > 0L))
  stop("the pilot failed to exercise first-layer selection re-entry")
if (!all(parallel_results$max_serial_parallel_difference == 0) ||
    !all(parallel_results$all_result_fields_identical))
  stop("serial and parallel first-layer outputs differ")

write.csv(parallel_results, file.path(output_dir,
  "first_layer_serial_parallel.csv"), row.names = FALSE)
write.csv(draw_records, file.path(output_dir,
  "first_layer_draw_records.csv"), row.names = FALSE)
write.csv(zero_results, file.path(output_dir,
  "first_layer_zero_perturbation_replay.csv"), row.names = FALSE)
write.csv(data.frame(check = c(
  "zero_perturbation_matches_existing_fs_mr_inference",
  "parent_identity_centering_and_selection_reentry",
  "two_term_bias_and_original_IJ_scale_recomputed",
  "GLM_and_Cox_serial_parallel_exact",
  "no_second_level_distributional_calibration"), status = rep("PASS", 5L)),
  file.path(output_dir, "first_layer_checks.csv"), row.names = FALSE)
writeLines(c(
  "PASS: first-layer MR/IJ GLM and Cox cases",
  "PASS: zero-perturbation replay matches fs_mr_inference() on identical inner multipliers",
  "PASS: both two-term bias components, IJ variance/SE and IJ CI endpoints agree",
  "PASS: selection re-entry occurred and the immediate-parent coefficient was used for centering",
  "PASS: one-worker and two-worker outputs are exactly identical",
  "PASS: no second-level T** law or prepivot calibration was computed"),
  file.path(output_dir, "first_layer_test_summary.txt"))
cat(paste(readLines(file.path(output_dir, "first_layer_test_summary.txt")),
          collapse = "\n"), "\n")
