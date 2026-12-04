# From the forestsearch root, set BLAS/OpenMP threads to one before starting R.
# Rscript --vanilla <study>/cox_application.R inspect       # reads completed CSVs
# Rscript --vanilla <study>/cox_application.R run 32        # runs/resumes fixed fits
#
# For an analyst's already fitted supported Cox DINA/GRF analysis:
# pkgload::load_all(".", quiet = TRUE)
# source("development_experimental/mr_exp_application_precision.R")
# source("<study>/cox_application.R")
# x <- mr_exp_application_precision(fit, "dev/scratch/my_cox_precision", workers = 8L,
#                                   requested_interval = "two-sided")
# cox_application_hr(x$final_intervals, x$endpoint_precision)
cox_application_hr <- function(log_intervals, endpoint_precision) {
  stopifnot(all(log_intervals$requested_interval == "two-sided"))
  ids <- c("fit", "rung", "target", "method")
  fields <- c("estimate", "lower_95", "upper_95", "lower_95_two_sided", "upper_95_two_sided")
  hr <- log_intervals[c(ids, "requested_available", "requested_precision_status", "reason")]
  for (field in fields) hr[[paste0("hr_", field)]] <- exp(log_intervals[[field]])
  key <- function(x) do.call(paste, c(unname(as.list(x[ids])), sep = "\r"))
  for (side in c("lower", "upper")) {
    name <- paste0(side, "_95_two_sided")
    rows <- endpoint_precision[endpoint_precision$endpoint == name, ]
    stopifnot(!anyDuplicated(rows[ids]))
    idx <- match(key(hr), key(rows))
    stopifnot(!anyNA(idx))
    hr[[paste0(side, "_precision_status")]] <- rows$status[idx]
  }
  hr
}

cox_application_show <- function(out) {
  read <- function(name) read.csv(file.path(out, name), na.strings = c("", "NA"))
  print(read("decisions.csv")[c("fit", "reporting_rung", "status", "reason")], row.names = FALSE)
  rows <- read("hr_intervals.csv")
  print(rows[c("fit", "target", "method", "hr_estimate", "hr_lower_95_two_sided",
               "hr_upper_95_two_sided", "requested_available", "lower_precision_status",
               "upper_precision_status", "requested_precision_status")], digits = 4, row.names = FALSE)
  unavailable <- rows[!rows$requested_available, c("fit", "target", "method", "reason")]
  if (nrow(unavailable)) print(unavailable, row.names = FALSE)
  invisible(rows)
}

cox_application_write_table <- function(value, path) {
  tmp <- tempfile(pattern = ".cox-application-", tmpdir = dirname(path))
  on.exit(unlink(tmp))
  write.csv(value, tmp, row.names = FALSE, na = "")
  if (file.exists(path)) {
    stopifnot(identical(unname(tools::md5sum(path)), unname(tools::md5sum(tmp))))
  } else stopifnot(file.rename(tmp, path))
}

cox_application_run <- function(study, workers) {
  stopifnot(length(workers) == 1L, is.finite(workers), workers >= 1, workers == as.integer(workers))
  out <- file.path(study, "results")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  pkgload::load_all(".", quiet = TRUE)
  source("development_experimental/mr_exp_application_precision.R", local = TRUE)
  source(file.path(study, "fixed_fits.R"), local = TRUE)
  fits <- cox_application_fits(study)
  groups <- c(DINA = 3L, GRF = 4L)[names(fits)]
  master <- 20261204L
  request <- "two-sided"
  checkpoint <- "dev/scratch/cox_application_20261204"
  sha <- function(p) digest::digest(file = p, algo = "sha256")
  file_hashes <- function(p) setNames(vapply(unname(p), sha, ""), names(p))
  caches <- setNames(file.path(study, "inputs", paste0(names(fits), ".rds")), names(fits))
  stopifnot(length(fits) > 0L, identical(names(groups), names(fits)), !anyNA(groups))
  fixed <- lapply(fits, mr_exp_precision_prepare)
  stopifnot(all(vapply(fixed, function(x) isTRUE(x$clinical$log_scale), logical(1))))
  original <- lapply(fixed, mr_exp_precision_provenance)
  streams <- lapply(groups, function(g) mr_exp_precision_streams(master, g))
  s <- do.call(rbind, lapply(names(fits), function(id) {
    do.call(rbind, lapply(seq_along(streams[[id]]), function(j) {
      st <- streams[[id]][[j]]
      data.frame(fit = id, rep = j, role = if (j == 9L) "reporting" else "diagnostic",
                 master_seed = master, stream_group = groups[[id]], component = names(st),
                 state = unname(vapply(st, paste, collapse = " ", FUN.VALUE = "")))
    }))
  }))
  stopifnot(!anyDuplicated(s$state))
  sources <- c(driver = file.path(study, "cox_application.R"), fits = file.path(study, "fixed_fits.R"),
               examples = file.path(dirname(study), "examples.R"))
  fixture <- file.path("development_experimental", "cox_s4_maxeffcons_pilot_2026-12-03",
                       "results", "trial_01.rds")
  plan <- list(master_seed = master, stream_groups = groups, requested_interval = request,
               ladder = mr_exp_precision_ladder(), streams = streams, provenance = original,
               fit_files_sha256 = file_hashes(caches), fixture_sha256 = sha(fixture),
               application_sources_sha256 = file_hashes(sources),
               assessment_source_sha256 = sha("development_experimental/mr_exp_application_precision.R"))
  # Publish/verify the plan and all 54 stream states before starting any chain.
  plan_path <- file.path(out, "preflight.rds")
  if (file.exists(plan_path)) stopifnot(identical(plan, readRDS(plan_path))) else
    mr_exp_precision_atomic(plan, plan_path)
  cox_application_write_table(s, file.path(out, "stream_manifest.csv"))
  times <- Sys.time()
  message("Frozen fits and streams saved. Starting/resuming ", request, " precision at ", times)
  z <- mr_exp_precision_study(fits, groups, workers, checkpoint, master, requested_interval = request)
  end <- Sys.time()
  stopifnot(identical(z$provenance, plan$provenance), identical(z$streams, streams),
            identical(z$assessment_source_sha256, plan$assessment_source_sha256),
            identical(z$requested_interval, request), identical(z$ladder, plan$ladder),
            identical(z$original_fits, fits), identical(file_hashes(caches), plan$fit_files_sha256))
  tables <- list(chains = z$chains, endpoint_precision = z$endpoint_precision,
                 interval_assessment = z$interval_assessment, decisions = z$decisions,
                 final_intervals = z$final_intervals, parent_counts = z$parents,
                 hr_intervals = cox_application_hr(z$final_intervals, z$endpoint_precision))
  for (name in names(tables)) cox_application_write_table(tables[[name]], file.path(out, paste0(name, ".csv")))
  for (id in names(fits)) {
    r <- z$final[[id]]
    compact <- list(analysis = r$analysis, intervals = r$intervals,
                    requested_interval = request, reporting_rung = z$selected[[id]],
                    precision = z$endpoint_precision[z$endpoint_precision$fit == id, ],
                    interval_assessment = z$interval_assessment[z$interval_assessment$fit == id, ],
                    decision = z$decisions[z$decisions$fit == id, ], streams = streams[[id]][[9L]],
                    provenance = z$provenance[[id]], checkpoint_key = r$key,
                    assessment_source_sha256 = z$assessment_source_sha256)
    p <- file.path(out, paste0("final_", id, ".rds"))
    if (file.exists(p)) {
      saved <- readRDS(p)
      stopifnot(identical(saved$checkpoint_key, compact$checkpoint_key),
                identical(saved$intervals, compact$intervals),
                identical(saved$precision, compact$precision),
                identical(saved$analysis$calibration$states, compact$analysis$calibration$states))
    } else mr_exp_precision_atomic(compact, p)
  }
  run <- data.frame(start = format(times, tz = "UTC", usetz = TRUE),
                    end = format(end, tz = "UTC", usetz = TRUE),
                    elapsed_seconds = as.numeric(difftime(end, times, units = "secs")), workers,
                    diagnostic_chains = nrow(unique(z$chains[c("fit", "rung", "rep")])),
                    reporting_chains = length(z$final), openblas = Sys.getenv("OPENBLAS_NUM_THREADS"),
                    omp = Sys.getenv("OMP_NUM_THREADS"), mkl = Sys.getenv("MKL_NUM_THREADS"),
                    blis = Sys.getenv("BLIS_NUM_THREADS"))
  if (file.exists(file.path(out, "run.csv"))) {
    dir.create(checkpoint, recursive = TRUE, showWarnings = FALSE)
    name <- paste0("resume-", format(times, "%Y%m%dT%H%M%OS6", tz = "UTC"), ".csv")
    cox_application_write_table(run, file.path(checkpoint, name))
  } else cox_application_write_table(run, file.path(out, "run.csv"))
  cox_application_show(out)
}

if (sys.nframe() == 0L) {
  study <- file.path("development_experimental", "learner_ci_2026-12-03", "cox_application_2026-12-04")
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) || identical(args, "inspect")) {
    cox_application_show(file.path(study, "results"))
  } else if (length(args) == 2L && args[1L] == "run") {
    cox_application_run(study, as.numeric(args[2L]))
  } else stop("Use 'inspect' or 'run <workers>' from the repository root.", call. = FALSE)
}
