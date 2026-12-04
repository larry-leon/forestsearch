# Run from any directory with the experimental package on the R library path.
# Rscript --vanilla installed_example.R inspect <study-directory> DINA two-sided
# Rscript --vanilla installed_example.R calibrate <fit.rds>
# Rscript --vanilla installed_example.R precision <fit.rds> <checkpoint-dir> <stream-group> <workers>
library(forestsearch)
args <- commandArgs(trailingOnly = TRUE)
mode <- match.arg(args[1L], c("inspect", "calibrate", "precision"))
if (mode == "inspect") {
  stopifnot(length(args) == 4L)
  # Archived study records. No learner fitting, bank generation or file writes.
  study <- args[2L]
  id <- args[3L]
  chains <- read.csv(file.path(study, "results", "chains.csv"))
  final <- readRDS(file.path(study, "results", paste0("final_", id, ".rds")))
  fit <- readRDS(file.path(study, "inputs", paste0(id, ".rds")))
  assessment <- mr_exp_assess_interval(chains[chains$fit == id, ],
                                       args[4L], final$intervals)
  print(mr_exp_summary(assessment, fits = setNames(list(fit), id)))
} else {
  saved <- readRDS(args[2L])
  if (mode == "calibrate") {
    stopifnot(length(args) == 2L)
    native_fit <- if (inherits(saved, "forestsearch")) saved else saved$analysis
    # Uses the stored native MR result. Generates calibration parents and children.
    result <- mr_exp_forestsearch_ci(native_fit, calibration = list(seed = 1L))
  } else {
    stopifnot(length(args) == 5L)
    # Explicit inference. Refreshes the complete bank chain on the fixed fit.
    result <- mr_exp_application_precision(saved, checkpoint_dir = args[3L],
      workers = as.integer(args[5L]), master_seed = 20261204L,
      stream_group = as.integer(args[4L]), requested_interval = "two-sided")
  }
  print(mr_exp_summary(result))
}
