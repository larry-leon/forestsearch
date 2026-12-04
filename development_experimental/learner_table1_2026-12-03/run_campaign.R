# Launch with run.sh. All paths and checkpoint IDs are relative to this checkout.
study <- "development_experimental/learner_table1_2026-12-03"
root <- normalizePath(getwd())
git <- function(...) system2("git", c(...), stdout = TRUE)
stopifnot(identical(root, normalizePath("~/Documents/GitHub/forestsearch")),
          identical(git("rev-parse", "--show-toplevel"), root),
          identical(git("branch", "--show-current"), "experimental/mr-development"),
          identical(git("merge-base", "--is-ancestor", "dac424ea", "HEAD"), character()))
args <- commandArgs(TRUE)
n_per_gap <- 10000L
gaps <- c(-1L, 0L, 1L)
gap_labels <- c("k_m1", "k_0", "k_p1")
seed <- 681203L
jobs <- data.frame(k = rep(gaps, n_per_gap), replicate_id = rep(seq_len(n_per_gap), each = 3L))
jobs$file <- file.path(gap_labels[match(jobs$k, gaps)], sprintf("rep_%05d.rds", jobs$replicate_id))

# One L'Ecuyer stream per deterministic (gap, replicate) key. Results do not
# depend on the number of workers, fork order, previous failures or restarts.
streams_for <- function(n) {
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(seed)
  streams <- vector("list", n)
  streams[[1L]] <- .Random.seed
  if (n >= 2L) for (j in 2:n) streams[[j]] <- parallel::nextRNGStream(streams[[j - 1L]])
  streams
}
verify_record <- function(x, k, id) {
  fields <- c("k", "replicate_id", "learner", "target", "method", "selection", "n_selected",
              "n_target", "truth", "unadjusted", "mr", "lower_95", "reason", "usable_roots",
              "outer_draws", "observed_usable", "n_family")
  stopifnot(is.data.frame(x), all(fields %in% names(x)), nrow(x) == 16L,
            all(x$k == k), all(x$replicate_id == id),
            setequal(tolower(x$learner), c("grf", "dina")),
            setequal(x$target, c("selected", "complement")), !anyNA(x$method),
            length(unique(x$method)) == 4L,
            !anyDuplicated(x[c("learner", "target", "method")]))
  invisible(TRUE)
}
save_atomic <- function(x, path) {
  tmp <- tempfile(".pending_", dirname(path))
  on.exit(if (file.exists(tmp)) unlink(tmp))
  saveRDS(x, tmp, compress = TRUE, version = 3)
  if (file.exists(path) || !file.rename(tmp, path)) stop("Cannot publish ", path)
}
if (identical(args, "--check-runner")) {
  a <- streams_for(6L)
  b <- streams_for(6L)
  stopifnot(identical(a, b), !anyDuplicated(vapply(a, paste, "", collapse = ",")),
            !anyDuplicated(jobs$file), all(table(jobs$k) == n_per_gap))
  tmp <- tempfile(fileext = ".rds")
  save_atomic(a[[2]], tmp)
  stopifnot(identical(readRDS(tmp), b[[2]]), inherits(try(save_atomic(b[[1]], tmp), TRUE), "try-error"))
  unlink(tmp)
  cat("Validated 30,000 unique paired keys, stable independent streams and atomic no-overwrite checkpoints.\n")
  quit(save = "no")
}
stopifnot(length(args) == 2L)
workers <- as.integer(args[[1L]])
session <- args[[2L]]
stopifnot(length(workers) == 1L, is.finite(workers), workers >= 1L, workers <= 28L,
          grepl("^[0-9]{8}T[0-9]{6}Z-[0-9]+$", session))
for (v in c("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "RCPP_PARALLEL_NUM_THREADS"))
  stopifnot(identical(Sys.getenv(v), "1"))

timestamp <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
checkpoint_root <- file.path(study, "campaign", "checkpoints")
for (d in gap_labels) dir.create(file.path(checkpoint_root, d), recursive = TRUE, showWarnings = FALSE)
pkgload::load_all(".", quiet = TRUE)
source("development_experimental/mr_exp_forestsearch_ci.R")
source(file.path(study, "trial.R"))
streams <- streams_for(nrow(jobs))
# Hash inference and generator inputs. Documentation-only commits leave them
# unchanged. The actual git revision and dependency versions are also recorded.
source_files <- c("DESCRIPTION", "NAMESPACE", sort(list.files("R", pattern = "\\.R$", full.names = TRUE)),
                  "development_experimental/mr_exp_forestsearch_ci.R",
                  file.path("development_experimental/mr_exp", paste0(c(
                    "mr_exp_mr_calibration", "mr_exp_blocked_calibration", "mr_exp_forest_identifier",
                    "mr_exp_native_reference", "mr_exp_native_calibration"), ".R")),
                  file.path(study, "trial.R"))
packages <- c("grf", "policytree", "Rcpp", "RcppEigen", "sandwich", "survival", "forestsearch")
signature <- list(data_seed = seed, rng = RNGkind(), subjects = 400L, per_gap = n_per_gap,
                  gaps = gaps, source_md5 = tools::md5sum(source_files),
                  package_versions = vapply(packages, function(p) as.character(packageVersion(p)), ""),
                  r_version = R.version.string)
stamp <- file.path(study, "campaign", "configuration.rds")
if (file.exists(stamp)) {
  if (!identical(readRDS(stamp), signature)) stop("Current input signature differs from these checkpoints")
} else {
  if (length(list.files(checkpoint_root, pattern = "^rep_[0-9]+\\.rds$", recursive = TRUE)))
    stop("Existing checkpoints lack their campaign configuration")
  save_atomic(signature, stamp)
}
jobs$path <- file.path(checkpoint_root, jobs$file)
done <- file.exists(jobs$path)
for (i in which(done)) {
  verify_record(readRDS(jobs$path[i]), jobs$k[i], jobs$replicate_id[i])
}
todo <- which(!done)
cat(sprintf("%s START session=%s revision=%s workers=%d completed=%d pending=%d\n",
            timestamp(), session, git("rev-parse", "HEAD"), workers, sum(done), length(todo)))
if (!length(todo)) quit(save = "no")
# Partition interleaved IDs among persistent forked trial workers. A worker
# flushes a complete paired trial before advancing. Missing IDs can be replayed
# with their original seeds even after a process or host failure.
shards <- split(todo, rep_len(seq_len(min(workers, length(todo))), length(todo)))
run_worker <- function(indices) {
  Sys.setenv("_R_CHECK_LIMIT_CORES_" = "TRUE")  # Native GRF uses its bounded 2-thread path.
  log <- file.path(study, "campaign", "logs", sprintf("%s-worker-%d.log", session, Sys.getpid()))
  for (j in seq_along(indices)) {
    i <- indices[j]
    k <- jobs$k[i]
    id <- jobs$replicate_id[i]
    tryCatch({
      result <- learner_table1_trial(k, id, streams[[i]])
      verify_record(result, k, id)
      save_atomic(result, jobs$path[i])
    }, error = function(e) {
      cat(sprintf("%s ERROR k=%+d replicate=%05d %s\n", timestamp(), k, id, conditionMessage(e)),
          file = log, append = TRUE)
      stop(e)
    })
    if (j == 1L || j %% 10L == 0L || j == length(indices)) {
      cat(sprintf("%s saved=%d/%d last_k=%+d last_replicate=%05d\n",
                  timestamp(), j, length(indices), k, id), file = log, append = TRUE)
    }
  }
  length(indices)
}
# Base parallel checks this same variable when forking. Only the coordinator
# clears it; every child restores the native learner cap before doing analysis.
Sys.unsetenv("_R_CHECK_LIMIT_CORES_")
counts <- parallel::mclapply(shards, run_worker, mc.cores = length(shards), mc.set.seed = FALSE)
failed <- vapply(counts, function(x) length(x) != 1L || !is.integer(x), TRUE)
if (any(failed)) stop("Worker failure. Examine campaign/logs/*-worker-*.log and resume pending IDs.")
stopifnot(sum(unlist(counts)) == length(todo), all(file.exists(jobs$path)))
cat(sprintf("%s COMPLETE session=%s paired_trials=%d\n", timestamp(), session, nrow(jobs)))
