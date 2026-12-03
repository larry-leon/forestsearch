#!/usr/bin/env Rscript
# Small deterministic serial/parallel equivalence test for the experimental
# dataset mapper and the existing forestsearch GLM/Cox MR + two-term IJ path.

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

mr_exp_test_make_task <- function(outcome, dataset_id, seed, n = 240L) {
  mr_exp_test_with_seed(seed, {
    x1 <- stats::rnorm(n)
    x2 <- 0.35 * x1 + sqrt(1 - 0.35^2) * stats::rnorm(n)
    A <- stats::rbinom(n, 1L, 0.5)
    if (identical(outcome, "glm")) {
      pr <- stats::plogis(-1.1 + 0.55 * A + 0.18 * x1 - 0.12 * x2)
      y <- stats::rbinom(n, 1L, pr)
      data <- data.frame(id = seq_len(n), A = A, Y = y, x1 = x1, x2 = x2)
      spec <- list(outcome_type = "binary", effect_measure = "OR",
                   treat.name = "A", outcome.name = "Y", event.name = NULL,
                   offset.name = NULL, adjust_covariates = NULL,
                   adverse_outcome = TRUE)
      fit_effect <- function(ix) stats::coef(stats::glm(
        Y ~ A, data = data[ix, , drop = FALSE], family = stats::binomial()))[["A"]]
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
      fit_effect <- function(ix) unname(stats::coef(survival::coxph(
        survival::Surv(time, event) ~ A, data = data[ix, , drop = FALSE],
        ties = "efron", timefix = TRUE))[["A"]])
    } else {
      stop("unknown test outcome")
    }

    candidates <- list(g1 = which(x1 > 0), g2 = which(x2 > 0))
    if (any(lengths(candidates) < 20L)) stop("test candidate too small")
    effects <- vapply(candidates, fit_effect, numeric(1))
    selected <- candidates[[which.max(effects)]]
    list(dataset_id = dataset_id, data = data, candidates = candidates,
         selected_members = selected, spec = spec,
         admission = list(effect_floor = NULL, consistency = NULL))
  })
}

mr_exp_test_worker <- function(task) {
  forestsearch::fs_mr_inference(
    df = task$data, candidates = task$candidates, spec = task$spec,
    selected_members = task$selected_members, admission = task$admission,
    reselection = "maxeff", draws = 120L, multiplier = "gaussian",
    seed = NULL, include_complement = TRUE, ci_method = "ij",
    ij_residual = "two_term", return_reselection = TRUE)
}

mr_exp_test_extract <- function(record) {
  g <- record$result
  c(selected_index = g$selected_index,
    selected_estimate = g$debiased$est,
    ij_variance = g$debiased$var_ij,
    ij_se = g$debiased$se_ij,
    ij_lower = g$debiased$lower,
    ij_upper = g$debiased$upper,
    complement_estimate = if (is.null(g$complement)) NA_real_ else g$complement$debiased$est,
    complement_ij_variance = if (is.null(g$complement)) NA_real_ else g$complement$debiased$var_ij,
    complement_ij_se = if (is.null(g$complement)) NA_real_ else g$complement$debiased$se_ij,
    complement_ij_lower = if (is.null(g$complement)) NA_real_ else g$complement$debiased$lower,
    complement_ij_upper = if (is.null(g$complement)) NA_real_ else g$complement$debiased$upper)
}

mr_exp_test_compare <- function(method, tasks, streams) {
  set.seed(1202L)
  caller_seed <- get(".Random.seed", envir = .GlobalEnv)
  serial <- mr_exp_map_datasets(tasks, mr_exp_test_worker, workers = 1L,
                                seed_streams = streams)
  stopifnot(identical(get(".Random.seed", envir = .GlobalEnv), caller_seed))
  parallel <- mr_exp_map_datasets(tasks, mr_exp_test_worker, workers = 2L,
                                  seed_streams = streams)
  stopifnot(identical(get(".Random.seed", envir = .GlobalEnv), caller_seed))
  if (any(vapply(serial, `[[`, character(1), "status") != "ok") ||
      any(vapply(parallel, `[[`, character(1), "status") != "ok")) {
    print(list(serial = lapply(serial, function(x) x[c("dataset_id", "status", "error")]),
                parallel = lapply(parallel, function(x) x[c("dataset_id", "status", "error")])))
    stop("GLM/Cox callback returned a failed dataset record", call. = FALSE)
  }
  stopifnot(identical(names(serial), names(parallel)),
            identical(unname(vapply(serial, `[[`, character(1), "status")),
                      rep("ok", length(tasks))),
            identical(unname(vapply(parallel, `[[`, character(1), "status")),
                      rep("ok", length(tasks))))

  rows <- lapply(seq_along(tasks), function(i) {
    a <- serial[[i]]; b <- parallel[[i]]
    stopifnot(identical(a$dataset_id, b$dataset_id),
              identical(a$result$selected_label, b$result$selected_label),
              !is.null(a$result$complement), !is.null(b$result$complement),
              identical(a$result$ij_residual, "two_term"),
              identical(b$result$ij_residual, "two_term"))
    va <- mr_exp_test_extract(a); vb <- mr_exp_test_extract(b)
    diffs <- abs(va - vb)
    stopifnot(all(is.finite(diffs)), max(diffs) <= 1e-12)
    row <- list(method = method, dataset_id = as.character(a$dataset_id),
      status_serial = a$status, status_parallel = b$status,
      selected_serial = a$result$selected_label,
      selected_parallel = b$result$selected_label,
      ij_source_serial = a$result$debiased$ij_source,
      ij_source_parallel = b$result$debiased$ij_source,
      complement_available = !is.null(a$result$complement),
      max_abs_difference = max(diffs), all_fields_identical = identical(va, vb))
    for (field in names(va)) {
      row[[paste0("serial_", field)]] <- unname(va[[field]])
      row[[paste0("parallel_", field)]] <- unname(vb[[field]])
    }
    as.data.frame(row, check.names = FALSE, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

glm_tasks <- list(
  glm_1 = mr_exp_test_make_task("glm", "glm_1", 331L),
  glm_2 = mr_exp_test_make_task("glm", "glm_2", 332L))
cox_tasks <- list(
  cox_1 = mr_exp_test_make_task("cox", "cox_1", 441L),
  cox_2 = mr_exp_test_make_task("cox", "cox_2", 442L))
all_tasks <- c(glm_tasks, cox_tasks)
all_streams <- mr_exp_make_rng_streams(length(all_tasks), seed = 20261203L)
glm_results <- mr_exp_test_compare("GLM", glm_tasks, all_streams[1:2])
cox_results <- mr_exp_test_compare("Cox", cox_tasks, all_streams[3:4])
results <- rbind(glm_results, cox_results)

# Verify that a callback exception becomes an ordered error record.
failure_tasks <- list(first = 1L, fails = 2L, last = 3L)
failure_streams <- mr_exp_make_rng_streams(3L, seed = 992L)
failure_result <- mr_exp_map_datasets(
  failure_tasks,
  function(x) { if (x == 2L) stop("intentional test error"); x },
  workers = 2L, seed_streams = failure_streams)
stopifnot(identical(names(failure_result), names(failure_tasks)),
          identical(unname(vapply(failure_result, `[[`, character(1), "status")),
                    c("ok", "error", "ok")),
          identical(failure_result[[2L]]$error, "intentional test error"))

random_tasks <- as.list(seq_len(4L))
names(random_tasks) <- paste0("random_", seq_along(random_tasks))
set.seed(713L)
random_caller_seed <- get(".Random.seed", envir = .GlobalEnv)
random_serial <- mr_exp_map_datasets(random_tasks,
  function(x) stats::rnorm(5L), workers = 1L, seed = 615L)
stopifnot(identical(get(".Random.seed", envir = .GlobalEnv), random_caller_seed))
random_parallel <- mr_exp_map_datasets(random_tasks,
  function(x) stats::rnorm(5L), workers = 2L, seed = 615L)
stopifnot(identical(get(".Random.seed", envir = .GlobalEnv), random_caller_seed),
          identical(lapply(random_serial, `[[`, "result"),
                    lapply(random_parallel, `[[`, "result")))

write.csv(results, file.path(output_dir, "serial_parallel_glm_cox.csv"), row.names = FALSE)
write.csv(data.frame(check = c("all_task_statuses_ok", "selected_and_IJ_fields_equal",
                               "complement_fields_equal", "caller_RNG_restored",
                               "ordered_failure_record", "default_seed_reproducible"),
                     status = rep("PASS", 6L)),
          file.path(output_dir, "test_checks.csv"), row.names = FALSE)
writeLines(c("PASS: GLM and Cox one-worker/two-worker comparisons",
             "PASS: identical selected labels, MR estimates, two-term IJ variance/SE and endpoints",
             "PASS: complement estimates, two-term IJ variance/SE and endpoints",
             "PASS: caller RNG state restored; independent per-task L'Ecuyer streams",
             "PASS: worker errors are retained in order with dataset identifiers",
             "PASS: default master seed gives identical stochastic callbacks across worker counts"),
           file.path(output_dir, "test_summary.txt"))
cat(paste(readLines(file.path(output_dir, "test_summary.txt")), collapse = "\n"), "\n")
