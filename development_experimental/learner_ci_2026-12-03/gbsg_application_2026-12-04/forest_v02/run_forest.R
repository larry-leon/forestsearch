# Run after prepare_forest.R and the focused parity checks; use run_forest.py
# to set threads, hold the study lock and record resources. Inspect reads CSVs.
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L, args %in% c("run", "inspect"))
study <- "development_experimental/learner_ci_2026-12-03/gbsg_application_2026-12-04"
forest <- file.path(study, "forest_v02")
out <- file.path(forest, "results")
if (args == "inspect") {
  for (name in c("decisions", "hr_intervals"))
    print(read.csv(file.path(out, paste0(name, ".csv"))), digits = 4, row.names = FALSE)
  quit(save = "no")
}
library(forestsearch)
source(file.path(forest, "forest_replay.R"))
source(file.path(forest, "reserve.R"), local = new.env())
streams <- read.csv(file.path(out, "forest_streams.csv"))
flat <- function(states) unlist(lapply(states, function(triple)
  vapply(triple, paste, collapse = " ", FUN.VALUE = "")), use.names = FALSE)
fitfile <- file.path(forest, "inputs/clinical.rds")
capture <- file.path(forest, "inputs/forest.rds")
hash <- function(p) digest::digest(file = p, algo = "sha256")
fixed <- readRDS(fitfile)
sha_before <- vapply(c(fitfile, capture), hash, "")
checkpoints <- "dev/scratch/gbsg_three_methods_20261204/checkpoints"
workers <- 16L # all independent A/B chains, eight diagnostic C slots, one reporting slot
stopifnot(all(Sys.getenv(c("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS")) == "1"))
start <- proc.time()[["elapsed"]]
p <- forest_mr_precision(fixed, checkpoints, workers = workers, master_seed = 20261204L,
                         stream_group = 9L, requested_interval = "two-sided")
elapsed <- proc.time()[["elapsed"]] - start
stopifnot(identical(flat(p$streams), as.character(streams$state)),
          identical(p$requested_interval, "two-sided"),
          identical(sha_before, vapply(c(fitfile, capture), hash, "")),
          identical(p$final_analysis$calibration$bank_streams, p$streams[[9L]]),
          all(p$final_intervals$rep == 9L), all(p$final_intervals$rung == p$reporting_rung))
# The reserved analysis and full-precision working-scale summaries have no
# multiplier dumps. Stream and content keys are kept in their original form.
put <- function(object, filename, csv = TRUE) {
  tmp <- tempfile(".result-", tmpdir = out)
  on.exit(unlink(tmp))
  target <- file.path(out, filename)
  if (csv) write.csv(object, tmp, row.names = FALSE, na = "") else saveRDS(object, tmp)
  if (file.exists(target)) stopifnot(identical(hash(target), hash(tmp)))
  else stopifnot(file.rename(tmp, target))
}
# Save the recorded rather than regenerated output of the ninth chain.
put(p, "precision.rds", FALSE)
display <- mr_exp_summary(p)$intervals
stopifnot(identical(fixed$original_fit$args_call_all$subgroup_method, "consistency"),
          all(display$measure == "HR"))
# Native forest fits store the identifier in args_call_all.
display$learner <- "Forest search"
tables <- list(log_intervals = p$final_intervals, hr_intervals = display,
               chains = p$diagnostic_intervals, endpoint_precision = p$endpoint_precision,
               interval_assessment = p$interval_assessment, parent_counts = p$parent_counts,
               decisions = p$decisions)
for (k in names(tables)) put(tables[[k]], paste0(k, ".csv"))
cat("Elapsed seconds", round(elapsed, 3), "\n")
print(p$decisions)
