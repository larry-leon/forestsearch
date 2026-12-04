# From the forestsearch root:
# Rscript --vanilla <study>/example_requested_interval.R DINA lower
# Rscript --vanilla <study>/example_requested_interval.R GRF upper
# Rscript --vanilla <study>/example_requested_interval.R GRF two-sided
# These commands read existing records only. An explicit third argument
# "inference" invokes the bank ladder on the cached fit.
args <- commandArgs(trailingOnly = TRUE)
learner <- if (length(args)) match.arg(args[1L], c("DINA", "GRF")) else "DINA"
request <- if (length(args) >= 2L) match.arg(args[2L], c("lower", "upper", "two-sided")) else "lower"
action <- if (length(args) >= 3L) match.arg(args[3L], c("reassess", "inference")) else "reassess"
stopifnot(length(args) <= 3L)
study <- file.path("development_experimental", "learner_ci_2026-12-03",
                   "application_precision_2026-12-04")
source("development_experimental/mr_exp_application_precision.R")

if (action == "reassess") {
  chains <- read.csv(file.path(study, "results", "chains.csv"))
  chains <- chains[chains$fit == learner, ]
  saved <- readRDS(file.path(study, "results", paste0("final_", learner, ".rds")))
  # The independent analysis is eligible for reuse only at the requested
  # decision's reporting rung. These two saved fits each have a rung-C final.
  record <- mr_exp_assess_interval(chains, requested_interval = request,
                                   final_intervals = saved$intervals)
  print(record$decisions, row.names = FALSE)
  if (!nrow(record$final_intervals)) stop("No matching independent reporting chain in this archive.")
  stopifnot(identical(record$decisions$reporting_rung, saved$reporting_rung))
  final_analysis <- saved$analysis
} else {
  # Launches inference on the fixed fit. Set numerical library threads to one
  # before starting R and choose PRECISION_WORKERS for the available machine.
  pkgload::load_all(".", quiet = TRUE)
  fit <- readRDS(file.path(study, "inputs", paste0(learner, ".rds")))
  record <- mr_exp_application_precision(
    fit, checkpoint_dir = file.path("dev/scratch/requested_interval_example", learner),
    workers = as.integer(Sys.getenv("PRECISION_WORKERS", "1")),
    stream_group = match(learner, c("DINA", "GRF")), requested_interval = request)
  final_analysis <- record$final_analysis
}
bounds <- record$final_intervals
show <- bounds$method %in% c("calibrated_ordinary", "calibrated_ij")
print(bounds[show, c("target", "method", record$endpoints, "requested_available",
                     "requested_precision_status")], row.names = FALSE)
p <- record$endpoint_precision
print(p[p$rung == bounds$rung[1L] & p$method == "calibrated_ordinary",
        c("target", "endpoint", "available", "paired_n", "endpoint_sd", "ordinary_se",
          "change", "paired_se", "status")], row.names = FALSE)
