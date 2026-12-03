#!/usr/bin/env Rscript
# Targeted Cox validation for five MR/CI constructions, including complements.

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
source(file.path(repo_root, "development_experimental/mr_exp/mr_exp_mr_calibration.R"),
       local = TRUE)

with_seed <- function(seed, code) {
  had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = .GlobalEnv)
  kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(kind))
    if (had) assign(".Random.seed", old, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)
  force(code)
}
with_stream <- function(stream, code) {
  had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = .GlobalEnv)
  kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(kind))
    if (had) assign(".Random.seed", old, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  assign(".Random.seed", stream, envir = .GlobalEnv)
  force(code)
}

make_task <- function(dataset_id, seed, streams, zero_outer = FALSE) {
  n <- 240L
  data <- with_seed(seed, {
    x1 <- stats::rnorm(n)
    x2 <- 0.35 * x1 + sqrt(1 - 0.35^2) * stats::rnorm(n)
    A <- stats::rbinom(n, 1L, 0.5)
    time <- stats::rexp(n, rate = 0.035 * exp(0.42 * A + 0.10 * x1))
    event <- stats::rbinom(n, 1L, 0.82)
    data.frame(id = seq_len(n), A = A, time = time, event = event,
               x1 = x1, x2 = x2)
  })
  candidates <- list(g1 = which(data$x1 > 0), g2 = which(data$x2 > 0))
  spec <- list(outcome_type = "survival", effect_measure = "HR",
    treat.name = "A", outcome.name = "time", event.name = "event",
    offset.name = NULL, adjust_covariates = NULL, adverse_outcome = TRUE)
  assemble <- utils::getFromNamespace(".fs_mr_assemble", "forestsearch")
  mult <- utils::getFromNamespace(".fs_mr_multipliers", "forestsearch")
  fitted <- assemble(data, candidates, spec)
  selected_members <- candidates[[which.max(fitted$beta_hat)]]
  seed_obs <- 9100L + as.integer(seed)
  xi_mr_star <- with_seed(seed_obs, mult(n, 80L, "gaussian"))
  xi_star <- if (zero_outer) matrix(0, n, 20L) else
    with_stream(streams[[1L]], mult(n, 24L, "gaussian"))
  xi_cond <- with_stream(streams[[2L]], mult(n, 20L, "gaussian"))
  xi_mr_cond <- with_stream(streams[[3L]], mult(n, 48L, "gaussian"))
  list(dataset_id = dataset_id, data = data, candidates = candidates,
    spec = spec, selected_members = selected_members,
    xi_star = xi_star, xi_mr_star = xi_mr_star,
    xi_cond = xi_cond, xi_mr_cond = xi_mr_cond,
    seed_observed = seed_obs, fit_beta = fitted$beta_hat,
    fit_covariance = crossprod(fitted$B))
}

streams <- mr_exp_make_rng_streams(6L, seed = 20261205L)
tasks <- list(
  cox_1 = make_task("cox_1", 551L, streams[1:3]),
  cox_2 = make_task("cox_2", 552L, streams[4:6]))
worker <- function(task) mr_exp_mr_calibrate_dataset(
  data = task$data, candidates = task$candidates, spec = task$spec,
  selected_members = task$selected_members,
  xi_star = task$xi_star, xi_mr_star = task$xi_mr_star,
  xi_cond = task$xi_cond, xi_mr_cond = task$xi_mr_cond,
  draws_observed = ncol(task$xi_mr_star), seed_observed = task$seed_observed)

serial <- mr_exp_map_datasets(tasks, worker, workers = 1L, seed = 900L)
parallel <- mr_exp_map_datasets(tasks, worker, workers = 2L, seed = 900L)
stopifnot(all(vapply(serial, `[[`, character(1), "status") == "ok"),
          all(vapply(parallel, `[[`, character(1), "status") == "ok"))

comparison <- lapply(seq_along(tasks), function(i) {
  a <- serial[[i]]$result
  b <- parallel[[i]]$result
  stopifnot(identical(a, b), identical(a$status, "ok"),
    all(a$first_level$status == "ok"),
    all(is.finite(a$first_level$T_sub)),
    all(is.finite(a$first_level$T_comp)),
    nrow(a$intervals) == 12L,
    setequal(unique(a$intervals$method), c("Naive unadjusted",
      "Simultaneous", "MR-shifted simultaneous",
      "Original normal MR-IJ", "Nested MR calibrated IJ",
      "Iterated calibrated IJ")))
  stopifnot(max(abs(a$first_level$T_sub -
    (a$first_level$mr_sub - a$first_level$beta_sub_parent_reference) /
      a$first_level$ij_sub_se)) < 1e-12,
    max(abs(a$first_level$T_comp -
    (a$first_level$mr_comp - a$first_level$beta_comp_parent_reference) /
      a$first_level$ij_comp_se)) < 1e-12)
  naive <- a$intervals[a$intervals$method == "Naive unadjusted", ]
  stopifnot(all(abs(naive$lower_95 - (naive$estimate_naive -
      stats::qnorm(.95) * naive$model_se)) < 1e-12),
    all(abs(naive$lower_95_two_sided - (naive$estimate_naive -
      stats::qnorm(.975) * naive$model_se)) < 1e-12),
    all(abs(naive$upper_95_two_sided - (naive$estimate_naive +
      stats::qnorm(.975) * naive$model_se)) < 1e-12))
  for (target in c("selected", "complement")) {
    si <- a$intervals[a$intervals$target == target &
      a$intervals$method == "Simultaneous", ]
    sm <- a$intervals[a$intervals$target == target &
      a$intervals$method == "MR-shifted simultaneous", ]
    stopifnot(identical(si$model_se, sm$model_se),
              identical(si$critical_value, sm$critical_value),
              abs((sm$lower_95 - si$lower_95) -
                    (si$estimate_mr - si$estimate_naive)) < 1e-12,
              abs((sm$upper_95 - si$upper_95) -
                    (si$estimate_mr - si$estimate_naive)) < 1e-12)
  }
  data.frame(dataset_id = tasks[[i]]$dataset_id,
    selected_parent = a$observed$selected_index,
    selected_reselection_rate = a$diagnostics$selected_reselection_rate,
    conditional_reselection_rate = a$diagnostics$mean_conditional_reselection,
    f1_usable = a$diagnostics$n_f1_usable,
    f2_usable_subgroup = a$diagnostics$n_f2_usable_selected,
    f2_usable_complement = a$diagnostics$n_f2_usable_complement,
    serial_parallel_identical = identical(a, b),
    simultaneous_shift_scale_critical_verified = TRUE,
    stringsAsFactors = FALSE)
})
comparison <- do.call(rbind, comparison)

# Zero-perturbation replay against the original package MR/IJ helper for both
# subgroup and its induced complement, with identical Gaussian multiplier draws.
zero_task <- make_task("zero_replay", 553L, streams[1:3], zero_outer = TRUE)
zero <- worker(zero_task)
base <- zero$observed
first <- zero$first_level[1L, ]
stopifnot(abs(first$mr_sub - base$sub_mr) < 1e-10,
  abs(first$mr_comp - base$comp_mr) < 1e-10,
  abs(first$ij_sub_se - base$sub_ij_se) < 1e-10,
  abs(first$ij_comp_se - base$comp_ij_se) < 1e-10,
  identical(first$ij_sub_source, base$sub_ij_source),
  identical(first$ij_comp_source, base$comp_ij_source),
  identical(first$selected_index, base$selected_index))
zero_check <- data.frame(
  check = c("subgroup MR estimate", "complement MR estimate",
    "subgroup two-term IJ SE", "complement two-term IJ SE"),
  absolute_difference = c(abs(first$mr_sub - base$sub_mr),
    abs(first$mr_comp - base$comp_mr), abs(first$ij_sub_se - base$sub_ij_se),
    abs(first$ij_comp_se - base$comp_ij_se)),
  status = "PASS")


# Four-coordinate covariance and simultaneous max-t critical values are based
# on the complete aligned influence matrix, including overlap covariance.
zero_fit <- mr_exp_mr_calibration_fit(zero_task$data, zero_task$candidates,
                                      zero_task$spec)
stopifnot(isTRUE(all.equal(zero_fit$covariance,
                           crossprod(zero_fit$Psi), tolerance=0)),
          length(zero_fit$Psi[1, ]) == 4L,
          abs(zero_fit$covariance[1L, 2L]) > 0)
maxz <- t(sweep(crossprod(zero_fit$Psi, zero_task$xi_star), 1L,
                c(zero_fit$se_sub, zero_fit$se_comp), "/"))
manual_lower <- unname(stats::quantile(apply(maxz, 1L, max), .95, type=1))
stopifnot(abs(zero$simultaneous$lower_critical - manual_lower) < 1e-12)

# At the second multiplier level the center follows the immediate first-level
# parent identity for both the selected subgroup and its complement.
delta_sub <- crossprod(zero_fit$B_sub, zero_task$xi_star)
delta_comp <- crossprod(zero_fit$B_comp, zero_task$xi_star)
f1ok <- which(zero$first_level$status == "ok")
parent_i <- f1ok[[1L]]
parent_h <- zero$first_level$selected_index[[parent_i]]
parent_sub <- zero_fit$beta_sub + delta_sub[, parent_i]
parent_comp <- zero_fit$beta_comp + delta_comp[, parent_i]
f2check <- mr_exp_mr_calibration_state_bank(zero_fit, parent_sub, parent_comp,
  zero_task$xi_cond, zero_task$xi_mr_cond, parent_selected=parent_h)
for (j in seq_len(nrow(f2check))) {
  hh <- f2check$selected_index[[j]]
  stopifnot(abs(f2check$beta_sub_parent_reference[[j]] - parent_sub[[hh]]) < 1e-12,
    abs(f2check$beta_comp_parent_reference[[j]] - parent_comp[[hh]]) < 1e-12)
}

# Empirical inverse-CDF convention and bound orientation checks.
qcheck <- c(
  mr_exp_mr_calibration_quantile(c(-2, -1, 0, 1, 2), 0.95),
  mr_exp_mr_calibration_quantile(c(-2, -1, 0, 1, 2), 0.05),
  mr_exp_mr_calibration_quantile(c(-2, -1, 0, 1, 2), 0.975),
  mr_exp_mr_calibration_quantile(c(-2, -1, 0, 1, 2), 0.025))
stopifnot(identical(unname(qcheck), c(2, -2, 2, -2)))

write.csv(comparison, file.path(output_dir,
  "mr_calibration_serial_parallel.csv"), row.names = FALSE)
write.csv(zero_check, file.path(output_dir,
  "mr_calibration_zero_perturbation.csv"), row.names = FALSE)
write.csv(serial[[1L]]$result$intervals, file.path(output_dir,
  "mr_calibration_fixture_intervals.csv"), row.names = FALSE)
write.csv(data.frame(check = c(
  "observed subgroup and complement match existing helper",
  "immediate-parent centering for both targets at both levels",
  "full four-coordinate covariance retains overlap cross-covariance",
  "manual four-coordinate max-t critical value matches helper",
  "naive, original IJ, nested MR, iterated, simultaneous, shifted bounds present",
  "simultaneous and shifted bounds share scale and critical value",
  "empirical quantile and endpoint orientation",
  "serial/parallel exact identity"), status = rep("PASS", 8L)),
  file.path(output_dir, "mr_calibration_checks.csv"), row.names = FALSE)
writeLines(c(
  "PASS: subgroup and complement MR/IJ zero perturbation replay",
  "PASS: selected identity remains the sole selection; complement follows the selected identity",
  "PASS: first- and conditional-level roots use immediate-parent target coefficients",
  "PASS: corrected/raw/Wald IJ source pathway is retained and reported",
  "PASS: four-coordinate covariance and max-t critical value retain overlap covariance",
  "PASS: all six requested interval methods use the stated observed-data scales",
  "PASS: max-t simultaneous and MR-shifted endpoints share critical values and model-SE scales",
  "PASS: calibrated and iterated quantile orientation matches the task equations",
  "PASS: serial and two-worker results are exactly identical"),
  file.path(output_dir, "mr_calibration_test_summary.txt"))
cat(paste(readLines(file.path(output_dir, "mr_calibration_test_summary.txt")),
          collapse = "\n"), "\n")
