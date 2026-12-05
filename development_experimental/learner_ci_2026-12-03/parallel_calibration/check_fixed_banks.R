# From the repository root, using the installed package in the supplied library:
# Rscript --vanilla <study>/parallel_calibration/check_fixed_banks.R LIBRARY
# An optional second argument selects an individual fixture.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:2)
.libPaths(c(normalizePath(args[1L]), .libPaths()))
library(forestsearch)
stopifnot(dirname(find.package("forestsearch")) == normalizePath(args[1L]))
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
study <- dirname(here)
forest <- file.path(study, "gbsg_application_2026-12-04/forest_v02")
ids <- if (length(args) == 2L) match.arg(args[2L], c("forest","DINA","GRF")) else c("forest","DINA","GRF")
if ("forest" %in% ids) source(file.path(forest, "forest_parallel.R"))
parallel_config <- list(plan = "multisession", workers = 2L)
hash <- function(x) digest::digest(x, algo = "sha256", serializeVersion = 2L)
file_hash <- function(p) digest::digest(file = p, algo = "sha256")
endpoints <- c("lower_95","upper_95","lower_95_two_sided","upper_95_two_sided")
execution_state <- function() {
  threads <- c("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS","VECLIB_MAXIMUM_THREADS")
  list(plan = lapply(future::plan("list"), class), workers = future::nbrOfWorkers(),
       thread_env = Sys.getenv(threads, unset = NA_character_), rng = .Random.seed)
}

# Check missingness, signs of infinite values and dimensions before comparing
# finite entries. Absolute tolerances are those of the existing fixture checks.
difference <- function(a, b, tol) {
  a <- as.matrix(a)
  b <- as.matrix(b)
  stopifnot(identical(dim(a), dim(b)), identical(unname(is.na(a)), unname(is.na(b))),
            identical(unname(is.infinite(a)), unname(is.infinite(b))),
            identical(sign(a[is.infinite(a)]), sign(b[is.infinite(b)])))
  good <- is.finite(a)
  err <- max(c(0, abs(a[good] - b[good])))
  stopifnot(err < tol)
  err
}
draw_bank <- function(n, draws) matrix(rnorm(n * draws), nrow = n)
fixture_banks <- function(id, n) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  if (id == "forest") {
    # Same small contingency/consistency fixture as forest_v02/verify_forest.R.
    # Ordinary saved-fit calibration consumes the stored native MR and IJ.
    set.seed(32611L)
    star <- draw_bank(n, 24L)
    inner <- draw_bank(n, 48L)
    return(list(star = star, inner = inner, keep_winners = TRUE))
  }
  # Original small Cox banks from package_api_2026-12-04/check_installed.R.
  set.seed(144L)
  observed <- draw_bank(n, 128L)
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(711L)
  parent <- parallel::nextRNGSubStream(.Random.seed)
  assign(".Random.seed", parent, .GlobalEnv)
  star <- draw_bank(n, 96L)
  assign(".Random.seed", parallel::nextRNGSubStream(parent), .GlobalEnv)
  list(observed_bank = observed, star = star, inner = draw_bank(n, 80L), keep_winners = TRUE)
}

run_fixture <- function(id) {
  is_forest <- id == "forest"
  if (is_forest) {
    path <- file.path(forest, "inputs/clinical.rds")
    input <- readRDS(path)
    native <- input$original_fit
    analyze <- function(...) forest_mr_fixed_ci(input, calibration = controls, ...)
    tol <- 2e-10
  } else {
    path <- file.path(study, "cox_application_2026-12-04/inputs", paste0(id, ".rds"))
    input <- readRDS(path)
    native <- input$analysis
    analyze <- function(...) mr_exp_forestsearch_ci(native, calibration = controls, ...)
    tol <- 1e-11
  }
  controls <- fixture_banks(id, length(input$subject_id))
  original <- c(file = file_hash(path), input = hash(input), banks = hash(controls))
  set.seed(9417L)
  caller <- execution_state()
  serial <- analyze()
  stopifnot(identical(execution_state(), caller))
  concurrent <- analyze(parallel_args = parallel_config)
  stopifnot(identical(execution_state(), caller),
            identical(original, c(file = file_hash(path), input = hash(input), banks = hash(controls))))
  original_mr <- native$mr_inference
  for (result in list(serial, concurrent)) {
    stopifnot(identical(native, result$analysis), identical(input$members, result$members),
              identical(input$subject_id, result$subject_id), identical(result$calibration$winner, original_mr$selected_index))
    if (is.null(result$calibration$states))
      stop(paste(unique(na.omit(result$intervals$reason)), collapse = "\n"))
    stopifnot(all(result$intervals$available))
    if (!is_forest) {
      observed_winners <- attr(result$calibration$observed, "inner_winners")[, 1L]
      stopifnot(identical(as.integer(observed_winners), as.integer(original_mr$reselection$winner)))
    }
  }
  a <- serial$calibration
  b <- concurrent$calibration
  sa <- a$states
  sb <- b$states
  worker <- attr(sb, "parallel_dispatch")
  pids <- worker$worker_pid
  children <- attr(sa, "inner_winners")
  stopifnot(length(pids) == ncol(controls$star), length(unique(pids)) == 2L,
            identical(worker$coordinator_pid, Sys.getpid()), all(pids != Sys.getpid()),
            identical(sa$selected_index, sb$selected_index), identical(a$fit, b$fit),
            identical(dim(children), c(ncol(controls$inner), ncol(controls$star))),
            identical(children, attr(sb, "inner_winners")), identical(a$parent_counts, b$parent_counts))
  count_fields <- c("n_inner_sub","n_inner_comp","ij_sub_source","ij_comp_source")
  stopifnot(all(vapply(count_fields, function(nm) identical(sa[[nm]], sb[[nm]]), logical(1))))
  mr_fields <- c("bias_sub_selection","bias_sub_fixed","bias_comp_selection","bias_comp_fixed","mr_sub","mr_comp")
  ij_fields <- paste0("ij_", rep(c("sub_","comp_"), each = 4L), c("raw","corrected","used","se"))
  mr_err <- difference(sa[mr_fields], sb[mr_fields], tol)
  ij_err <- difference(sa[ij_fields], sb[ij_fields], tol)
  roots <- function(cal) {
    s <- cal$states
    fit <- cal$fit
    j <- s$selected_index
    norm <- sqrt(colSums(fit$Psi ^ 2))
    data.frame(ij_sub = s$T_sub, ij_comp = s$T_comp,
               ordinary_sub = (s$mr_sub - fit$beta_sub[j]) / norm[j],
               ordinary_comp = (s$mr_comp - fit$beta_comp[j]) / norm[length(fit$beta_sub) + j])
  }
  root_err <- difference(roots(a), roots(b), tol)
  values <- c("estimate", endpoints)
  endpoint_err <- difference(serial$intervals[values], concurrent$intervals[values], tol)
  measures <- c("target","method","available","reason","observed_usable","usable_roots","observed_ij_source")
  stopifnot(identical(serial$intervals[measures], concurrent$intervals[measures]))
  reference_err <- NA_real_
  if (!is_forest) {
    # These saved analyses already contain the accepted serial endpoint values.
    reference_err <- difference(input$intervals[values], serial$intervals[values], tol)
  }
  info <- data.frame(fixture = id, subjects = length(input$subject_id),
    candidates = length(a$fit$labels), observed_draws_stored = original_mr$settings$draws,
    parents = nrow(sa), shared_inner = ncol(controls$inner), parent_selections = sum(!is.na(sa$selected_index)),
    child_identities_checked = length(children), available_calibrated_intervals = sum(a$intervals$available),
    roots_sub = sum(is.finite(sa$T_sub)), roots_comp = sum(is.finite(sa$T_comp)),
    mr_max_abs_diff = mr_err, ij_max_abs_diff = ij_err, root_max_abs_diff = root_err,
    estimate_endpoint_max_abs_diff = endpoint_err, saved_reference_max_abs_diff = reference_err,
    tolerance = tol, coordinator_pid = Sys.getpid(),
    worker_pids = paste(sort(unique(pids)), collapse = ";"),
    parents_per_worker = paste(as.integer(table(pids)), collapse = ";"),
    input_file_sha256 = unname(original["file"]), supplied_banks_sha256 = unname(original["banks"]),
    input_and_banks_unchanged = TRUE, caller_rng_plan_thread_env_restored = TRUE)
  write.csv(info, file.path(here, paste0("validation_", id, ".csv")), row.names = FALSE, na = "")
  print(info[, c("fixture","parents","shared_inner","worker_pids","estimate_endpoint_max_abs_diff")], row.names = FALSE)
}
invisible(lapply(ids, run_fixture))
