# Rscript --vanilla run.R [new_results_directory] [optional_new_full_fit_directory]
# Rscript --vanilla run.R --installed new_results_directory [new_full_fit_directory [method]]
# The only data input is survival::gbsg. Each identifier is called once.
args <- commandArgs(TRUE)
installed <- identical(args[1L], "--installed")
if (installed) args <- args[-1L]
if (installed) stopifnot(length(args) >= 1L, length(args) <= 3L) else stopifnot(length(args) <= 2L)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
out <- if (length(args)) args[[1L]] else file.path(here, "results")
archive <- if (length(args) >= 2L) args[[2L]]
lib <- Sys.getenv("GBSG_FORESTSEARCH_LIB")
if (nzchar(lib)) .libPaths(c(normalizePath(lib, mustWork = TRUE), .libPaths()))
library(forestsearch)
if (installed && nzchar(lib))
  stopifnot(identical(find.package("forestsearch"), normalizePath(file.path(lib, "forestsearch"))))
stopifnot("parallel_args" %in% names(formals(mr_exp_forestsearch_ci)))
if (!installed)
  stopifnot(is.function(environment(mr_exp_forestsearch_ci)$mr_exp_dispatch_calibration),
            is.function(getFromNamespace(".mr_exp_forest_worker_scan", "forestsearch")))
source(file.path(here, "design.R"))
if (!installed) source(file.path(here, "fresh_forest.R"))
design <- gbsg_design()
tags <- names(design$options)
if (length(args) == 3L) {
  stopifnot(args[[3L]] %in% tags)
  tags <- args[[3L]]
}
if (any(file.exists(file.path(out, tags)))) stop("Choose an output directory without prior method results.")
if (!is.null(archive) && any(file.exists(file.path(archive, paste0(tags, ".rds")))))
  stop("Choose a fresh full-fit directory.")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (!is.null(archive)) dir.create(archive, recursive = TRUE, showWarnings = FALSE)
threads <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
do.call(Sys.setenv, as.list(setNames(rep("1", length(threads)), threads)))
stopifnot(parallelly::availableCores() >= design$parallel_args$workers,
          parallelly::freeConnections() > design$parallel_args$workers)
write_csv <- function(x, path) utils::write.csv(x, path, row.names = FALSE, na = "")
save_rds <- function(x, path) {
  tmp <- tempfile(tmpdir = dirname(path))
  saveRDS(x, tmp)
  stopifnot(!file.exists(path), file.rename(tmp, path))
}
sha <- function(x) digest::digest(x, algo = "sha256", serializeVersion = 2L)
write_csv(data.frame(package = c("forestsearch", "survival", "grf", "future", "doFuture", "parallelly"),
                     version = vapply(c("forestsearch","survival","grf","future","doFuture","parallelly"),
                       function(x) as.character(utils::packageVersion(x)), "")),
          file.path(out, "packages.csv"))
versions <- data.frame(R = R.version.string, installed = find.package("forestsearch"),
  installed_code_sha256 = digest::digest(file = file.path(find.package("forestsearch"), "R/forestsearch.rdb"),
                                         algo = "sha256"), data_sha256 = sha(design$data),
  logical_cpus = as.integer(parallelly::availableCores()), free_connections = parallelly::freeConnections(),
  started = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
if (installed) versions$entry_point <- "forestsearch::mr_exp_forestsearch_ci"
write_csv(versions, file.path(out, "provenance.csv"))

analyze_once <- function(tag, opts) {
  if (tag == "GRF") {
    # The original fit used the package's two-thread GRF helper. Apply that
    # convention locally while retaining scheduler, cpuset and cgroup limits
    # for the explicitly requested 70 separate calibration processes.
    prior_flag <- Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = NA_character_)
    methods <- names(parallelly::availableCores(which = "all", na.rm = FALSE))
    prior_options <- options(parallelly.availableCores.methods = setdiff(methods, "_R_CHECK_LIMIT_CORES_"))
    Sys.setenv("_R_CHECK_LIMIT_CORES_" = "TRUE")
    on.exit({
      options(prior_options)
      if (is.na(prior_flag)) Sys.unsetenv("_R_CHECK_LIMIT_CORES_")
      else Sys.setenv("_R_CHECK_LIMIT_CORES_" = prior_flag)
    })
    stopifnot(identical(getFromNamespace(".fs_grf_num_threads", "forestsearch")(), 2L),
              parallelly::availableCores() >= design$parallel_args$workers)
  }
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(opts$seedit)
  if (tag == "forest" && !installed) return(fresh_forest(opts, design$calibration, design$parallel_args))
  do.call(forestsearch::mr_exp_forestsearch_ci, c(opts, list(calibration = design$calibration)))
}

publish <- function(tag, x, elapsed, folder) {
  cal <- x$calibration
  dispatch <- attr(cal$states, "parallel_dispatch")
  pids <- dispatch$worker_pid
  per_worker <- table(pids)
  mr <- x$analysis$mr_inference
  ids <- as.character(design$data$id)
  selected <- x$members$selected
  comp <- setdiff(seq_along(ids), selected)
  stopifnot(identical(ids, as.character(x$subject_id)), !anyDuplicated(selected))
  if (length(selected)) stopifnot(setequal(comp, x$members$complement))
  if (length(pids)) stopifnot(length(pids) == design$calibration$outer_draws,
                              all(pids != dispatch$coordinator_pid), length(per_worker) <= 70L)
  seed <- design$options[[tag]]$seedit
  n <- cal$bank_sizes
  count <- function(x) if (length(x)) as.integer(x) else NA_integer_
  record <- data.frame(method = tag, selected_rule = paste(x$analysis$sg.harm, collapse = " & "),
    observed = count(mr$settings$draws), parents = count(n["outer"]), inner = count(n["inner"]),
    seed = seed, requested_workers = design$parallel_args$workers, pool_size = count(dispatch$pool_size),
    workers = if (length(pids)) length(per_worker) else NA_integer_,
    min_parents = if (length(pids)) min(per_worker) else NA_integer_,
    max_parents = if (length(pids)) max(per_worker) else NA_integer_,
    elapsed_seconds = elapsed, coordinator_pid = Sys.getpid(), candidate_rows = count(mr$n_family),
    input_sha256 = sha(ids), family_sha256 = if (is.null(cal$fit)) NA_character_ else sha(cal$fit$candidates),
    native_usable_sub = count(mr$debiased$ij_draws), native_usable_comp = count(mr$complement$debiased$ij_draws),
    native_ij_source_sub = if (length(mr$debiased$ij_source)) mr$debiased$ij_source else NA_character_,
    native_ij_source_comp = if (length(mr$complement$debiased$ij_source)) mr$complement$debiased$ij_source else NA_character_)
  arm_counts <- do.call(rbind, lapply(c("selected", "complement"), function(target) {
    ix <- if (target == "selected") selected else comp
    do.call(rbind, lapply(0:1, function(arm) {
      ix_arm <- ix[design$data$hormon[ix] == arm]
      data.frame(target, hormon = arm, subjects = length(ix_arm), events = sum(design$data$status[ix_arm]))
    }))
  }))
  write_csv(record, file.path(folder, "run.csv"))
  write_csv(x$intervals, file.path(folder, "intervals.csv"))
  write_csv(arm_counts, file.path(folder, "counts.csv"))
  write_csv(data.frame(id = ids, selected = seq_along(ids) %in% selected), file.path(folder, "membership.csv"))
  write_csv(data.frame(parent = seq_along(pids), pid = as.integer(pids)), file.path(folder, "dispatch.csv"))
  if (length(cal$parent_counts)) write_csv(cal$parent_counts, file.path(folder, "parent_counts.csv"))
  save_rds(list(native_mr = mr, intervals = x$intervals, states = cal$states,
                observed = cal$observed, bank_sizes = n, bank_seeds = cal$bank_seeds,
                members = x$members, subject_id = x$subject_id), file.path(folder, "numerical.rds"))
  print(record[c("method", "selected_rule", "workers", "elapsed_seconds")], row.names = FALSE)
}

failures <- character()
for (tag in tags) {
  dir_now <- file.path(out, tag)
  dir.create(dir_now)
  message(format(Sys.time()), " Starting ", tag)
  warning_messages <- character()
  start <- proc.time()[["elapsed"]]
  attempt <- tryCatch(withCallingHandlers(
    analyze_once(tag, design$options[[tag]]),
    warning = function(w) warning_messages <<- c(warning_messages, conditionMessage(w))
  ), error = identity)
  elapsed <- proc.time()[["elapsed"]] - start
  counts <- table(warning_messages)
  write_csv(data.frame(message = as.character(names(counts)), occurrences = as.integer(counts)),
            file.path(dir_now, "warnings.csv"))
  if (inherits(attempt, "error")) {
    failures <- c(failures, tag)
    write_csv(data.frame(method = tag, elapsed_seconds = elapsed, reason = conditionMessage(attempt)),
              file.path(dir_now, "failure.csv"))
    message(tag, " returned an error: ", conditionMessage(attempt))
  } else {
    if (!is.null(archive)) save_rds(attempt, file.path(archive, paste0(tag, ".rds")))
    publish(tag, attempt, elapsed, dir_now)
    expected <- expand.grid(target = c("selected", "complement"),
                            method = c("Naive unadjusted", "Original normal MR-IJ",
                                       "calibrated_ordinary", "calibrated_ij"),
                            stringsAsFactors = FALSE)
    rows <- attempt$intervals
    if (!identical(sort(paste(rows$target, rows$method)), sort(paste(expected$target, expected$method))) ||
        !all(rows$available %in% TRUE & is.finite(rows$lower_95_two_sided) &
             is.finite(rows$upper_95_two_sided))) {
      failures <- c(failures, tag)
      message(tag, " returned incomplete intervals. See intervals.csv for target-specific reasons.")
    }
    message(format(Sys.time()), " Saved ", tag)
  }
  rm(attempt)
  gc(verbose = FALSE)
}
if (length(failures)) stop("Incomplete method(s): ", paste(failures, collapse = ", "))
