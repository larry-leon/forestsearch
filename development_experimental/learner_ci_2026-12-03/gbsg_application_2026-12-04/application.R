# Run from this checkout's root, with the experimental installation on the R library path.
# preflight freezes both input files, installed code, and all 54 RNG substreams.
# run-one DINA 16 / run-one GRF 16 explicitly run or resume independent fixed-fit studies.
# inspect [DINA|GRF] only reads the completed presentation tables.
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1L] else "inspect"
study <- file.path("development_experimental", "learner_ci_2026-12-03", "gbsg_application_2026-12-04")
results <- file.path(study, "results")
ids <- c("DINA", "GRF")
groups <- c(DINA = 7L, GRF = 8L)
master <- 20261204L
request <- "two-sided"
scratch <- "dev/scratch/gbsg_application_20261204"
if (!mode %in% c("preflight", "run-one", "inspect"))
  stop("Use preflight, run-one <learner> <workers>, or inspect [learner].")

if (mode == "inspect") {
  stopifnot(length(args) <= 2L)
  show <- if (length(args) == 2L) match.arg(args[2L], ids) else ids
  for (id in show) {
    message(id, " GBSG")
    out <- file.path(results, id)
    for (name in c("run", "decisions", "hr_intervals")) {
      path <- file.path(out, paste0(name, ".csv"))
      if (file.exists(path)) print(read.csv(path, na.strings = c("NA", "")), digits = 4L, row.names = FALSE)
      else if (name == "hr_intervals") stop("Completed intervals missing for ", id)
    }
  }
  quit(save = "no", status = 0L)
}

library(forestsearch)
stopifnot(all(c("mr_exp_forestsearch_ci", "mr_exp_application_precision", "mr_exp_summary") %in%
                getNamespaceExports("forestsearch")))
dir.create(results, recursive = TRUE, showWarnings = FALSE)
sha <- function(x) digest::digest(x, algo = "sha256", serializeVersion = 2L)
sha_file <- function(path) digest::digest(file = path, algo = "sha256")
input_file <- function(id) file.path(study, "inputs", paste0(id, ".rds"))
clock_utc <- function(time) format(time, "%Y-%m-%dT%H:%M:%OS3Z", tz = "UTC")

# Compare or atomically publish a single complete artifact, including on resume.
publish <- function(x, path, csv = FALSE) {
  tmp <- tempfile(".pending-", tmpdir = dirname(path))
  on.exit(unlink(tmp))
  if (csv) write.csv(x, tmp, row.names = FALSE, na = "") else saveRDS(x, tmp)
  if (file.exists(path)) {
    if (!identical(sha_file(tmp), sha_file(path))) stop("Existing output differs: ", path)
  } else if (!file.rename(tmp, path)) stop("Unable to publish ", path)
}

# Reconstruct the declared streams independently from the package's returned states.
# This CLI's preflight runs in its own process and never constructs a multiplier bank.
stream_plan <- function(group) {
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(master)
  s <- .Random.seed
  for (i in seq_len((group - 1L) * 9L)) s <- parallel::nextRNGStream(s)
  states <- vector("list", 9L)
  for (i in seq_along(states)) {
    parent <- parallel::nextRNGSubStream(s)
    states[[i]] <- list(observed = s, star = parent, inner = parallel::nextRNGSubStream(parent))
    s <- parallel::nextRNGStream(s)
  }
  states
}

package_record <- function() {
  place <- find.package("forestsearch")
  payload <- list.files(file.path(place, "mr-exp"), full.names = TRUE)
  stopifnot(length(payload) > 0L)
  # Frozen package resources plus identities of the actual installed public functions.
  functions <- c("mr_exp_forestsearch_ci", "mr_exp_application_precision", "mr_exp_assess_interval")
  public <- vapply(functions, function(name) {
    fun <- utils::removeSource(getExportedValue("forestsearch", name))
    sha(list(formals(fun), body(fun)))
  }, "")
  list(version = as.character(packageVersion("forestsearch")), R = R.version.string,
       BLAS = unname(extSoftVersion()["BLAS"]),
       installed_resources_sha256 = setNames(vapply(payload, sha_file, ""), basename(payload)),
       public_api_sha256 = public)
}

fixed_record <- function(id) {
  f <- readRDS(input_file(id))
  native <- f$analysis
  stopifnot(inherits(native, "forestsearch"), identical(toupper(native$subgroup_method), id))
  clinical <- f$calibration$fit
  z <- native$mr_inference
  selected <- length(f$members$selected)
  reason <- if (!selected) "Native identifier selected no subgroup." else if (is.null(z$debiased)) {
    paste(c(f$native_mr_reason, z$note, "No native observed MR estimate."), collapse = " ")
  } else if (!identical(z$settings$multiplier, "gaussian")) {
    "The saved native MR result did not use Gaussian multipliers."
  } else if (is.null(clinical)) {
    r <- na.omit(unique(f$intervals$reason[f$intervals$method %in% c("calibrated_ordinary", "calibrated_ij")]))
    paste(c("Fixed clinical replay coordinates unavailable.", as.character(r)), collapse = " ")
  } else NA_character_
  if (is.na(reason)) stopifnot(identical(f$subject_id, clinical$subject_id), isTRUE(clinical$log_scale))
  list(subject_sha256 = sha(f$subject_id), members_sha256 = sha(f$members),
       family_sha256 = sha(clinical$candidates), clinical_sha256 = sha(clinical),
       influence_sha256 = sha(clinical$Psi), settings_sha256 = sha(native$args_call_all),
       native_mr_sha256 = sha(z), native_learner = native$subgroup_method,
       selected_rule = as.character(native$sg.harm), subjects = length(f$subject_id),
       n_selected = selected, n_complement = length(f$members$complement),
       candidates = length(clinical$candidates), precision_prerequisite = reason)
}

plan_file <- file.path(results, "preflight.rds")
if (mode == "preflight") {
  stopifnot(length(args) == 1L)
  streams <- lapply(groups, stream_plan)
  plan <- list(master_seed = master, stream_groups = groups, requested_interval = request,
               ladder = data.frame(rung = c("A","B","C"), observed = c(2000L,5000L,10000L),
                                   outer = c(500L,1000L,4000L), inner = c(500L,5000L,10000L)),
               streams = streams, fit_files_sha256 = setNames(vapply(ids, function(id)
                 sha_file(input_file(id)), ""), ids),
               inputs = setNames(lapply(ids, fixed_record), ids), package = package_record(),
               driver_sha256 = sha_file(file.path(study, "application.R")))
  states <- do.call(rbind, lapply(ids, function(id) do.call(rbind, lapply(seq_len(9L), function(i) {
    triple <- streams[[id]][[i]]
    data.frame(fit = id, rep = i, role = if (i == 9L) "reporting" else "diagnostic",
               master_seed = master, stream_group = groups[[id]], component = names(triple),
               state = unname(vapply(triple, paste, collapse = " ", FUN.VALUE = "")),
               sha256 = unname(vapply(triple, sha, "")))
  }))))
  stopifnot(nrow(states) == 54L, !anyDuplicated(states$state))
  publish(states, file.path(results, "stream_manifest.csv"), csv = TRUE)
  publish(plan, plan_file)
  message("Frozen preflight plan ", sha_file(plan_file))
  quit(save = "no", status = 0L)
}

stopifnot(length(args) == 3L)
id <- match.arg(args[2L], ids)
workers <- as.integer(args[3L])
stopifnot(!is.na(workers), workers >= 1L, workers <= 16L)
plan <- readRDS(plan_file)
stopifnot(identical(plan$requested_interval, request), identical(plan$master_seed, master),
          identical(plan$stream_groups, groups), identical(plan$package, package_record()),
          identical(plan$driver_sha256, sha_file(file.path(study, "application.R"))),
          identical(plan$fit_files_sha256[[id]], sha_file(input_file(id))),
          identical(plan$inputs[[id]], fixed_record(id)))
threads <- Sys.getenv(c("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"))
if (any(threads != "1")) stop("Launch with one numerical-library thread per worker.")
fit <- readRDS(input_file(id))
out <- file.path(results, id)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
full <- file.path(out, "precision.rds")
elapsed_origin <- Sys.time()
reason <- plan$inputs[[id]]$precision_prerequisite
runtime <- file.path(out, "run.csv")
if (is.na(reason)) {
  if (file.exists(full)) {
    p <- readRDS(full)
    stopifnot(identical(p$streams, plan$streams[[id]]),
              identical(p$requested_interval, request),
              identical(p$original_fit$subject_id, fit$subject_id),
              identical(p$original_fit$members, fit$members),
              identical(p$original_fit$calibration$fit, fit$calibration$fit))
  } else {
    p <- mr_exp_application_precision(fit, file.path(scratch, "checkpoints", id),
                                      workers = workers, master_seed = master,
                                      stream_group = groups[[id]], requested_interval = request)
    stopifnot(identical(p$streams, plan$streams[[id]]), identical(p$requested_interval, request),
              identical(p$original_fit, fit), identical(sha_file(input_file(id)), plan$fit_files_sha256[[id]]))
    publish(p, full)
  }
  status <- "precision completed"
  decision <- p$decisions
  diag_chains <- nrow(unique(p$diagnostic_intervals[c("rung", "rep")]))
  reports <- length(unique(p$final_intervals$rep))
  stopifnot(reports == 1L, all(p$final_intervals$rep == 9L))
  tables <- list(log_intervals = p$final_intervals,
                 hr_intervals = mr_exp_summary(p)$intervals, chains = p$diagnostic_intervals,
                 endpoint_precision = p$endpoint_precision, interval_assessment = p$interval_assessment,
                 parent_counts = p$parent_counts, decisions = decision)
  digest_out <- sha_file(full)
} else {
  # An absent selection or unsupported MR result remains part of the application.
  # Preserve each native row and any method-specific reason from the frozen analysis.
  status <- "precision unavailable"
  diag_chains <- 0L
  reports <- 0L
  tables <- list(log_intervals = fit$intervals,
                 hr_intervals = mr_exp_summary(fit, requested_interval = request)$intervals,
                 decisions = data.frame(fit = id, requested_interval = request, reporting_rung = NA_character_,
                                        status = status, reason = reason, diagnostics_complete = FALSE,
                                        reporting_result = "no reporting chain"))
  digest_out <- NA_character_
}
finished <- Sys.time()
if (!file.exists(runtime)) {
  run <- data.frame(fit = id, status = status, reason = reason, workers = workers,
                    start_utc = clock_utc(elapsed_origin), end_utc = clock_utc(finished),
                    elapsed_seconds = as.numeric(difftime(finished, elapsed_origin, units = "secs")),
                    diagnostic_chains = diag_chains, reporting_chains = reports,
                    input_sha256 = plan$fit_files_sha256[[id]], output_sha256 = digest_out,
                    preflight_sha256 = sha_file(plan_file))
  publish(run, runtime, csv = TRUE)
} else {
  recorded <- read.csv(runtime, na.strings = c("", "NA"))
  stopifnot(identical(recorded$input_sha256, plan$fit_files_sha256[[id]]),
            identical(recorded$preflight_sha256, sha_file(plan_file)),
            !is.na(reason) || identical(recorded$output_sha256, digest_out))
}
for (name in names(tables)) {
  if (!is.null(tables[[name]])) publish(tables[[name]], file.path(out, paste0(name, ".csv")), csv = TRUE)
}
message(id, " ", status, " at ", clock_utc(finished))
