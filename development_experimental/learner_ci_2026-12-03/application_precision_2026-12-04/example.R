# Run from the forestsearch root with numerical-library threads set to one.
# Default: inspect the saved independent result, without starting any chains.
# Optional first argument: DINA or GRF. Second: inspect, study, or reproduce.
args <- commandArgs(trailingOnly = TRUE)
id <- if (length(args)) match.arg(args[1L], c("DINA", "GRF")) else "DINA"
action <- if (length(args) > 1L) match.arg(args[2L], c("inspect", "study", "reproduce")) else "inspect"
study <- "development_experimental/learner_ci_2026-12-03/application_precision_2026-12-04"
final <- readRDS(file.path(study, "results", paste0("final_", id, ".rds")))
fit <- readRDS(file.path(study, "inputs", paste0(id, ".rds")))
show_bounds <- function(rows) {
  print(rows[rows$method == "calibrated_ordinary",
    c("target", "rung", "estimate", "ordinary_se", "lower_95", "lower_available",
      "observed_usable", "usable_roots", "precision_status")], row.names = FALSE)
}
if (action == "inspect") {
  show_bounds(final$intervals)
} else {
  pkgload::load_all(".", quiet = TRUE)
  source("development_experimental/mr_exp_application_precision.R")
  group <- if (id == "DINA") 1L else 2L
  if (action == "study") {
    # Set workers to the concurrent chains affordable on your machine.
    result <- mr_exp_application_precision(fit,
      checkpoint_dir = file.path("dev/scratch/application_precision_example", id),
      workers = as.integer(Sys.getenv("PRECISION_WORKERS", "1")),
      master_seed = 20261204L, stream_group = group)
    show_bounds(result$final_intervals)
    print(result$precision[result$precision$method == "calibrated_ordinary",
      c("rung", "target", "available", "endpoint_sd", "sd_ratio", "change", "paired_se", "status")])
  } else {
    # Reproduce only the reporting execution on its preassigned stream.
    fixed <- mr_exp_precision_prepare(fit)
    sizes <- subset(mr_exp_precision_ladder(), rung == final$reporting_rung)
    streams <- mr_exp_precision_streams(20261204L, group)[[9L]]
    stopifnot(identical(streams, final$streams))
    banks <- mr_exp_precision_banks(fixed$subject_id, sizes, streams)
    result <- do.call(mr_exp_precision_chain, c(list(fixed = fixed, streams = streams), banks))
    stopifnot(identical(result$intervals, final$analysis$intervals),
              identical(result$calibration$states, final$analysis$calibration$states))
    show_bounds(final$intervals)
  }
}
