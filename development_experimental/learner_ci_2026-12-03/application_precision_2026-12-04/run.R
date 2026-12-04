# Run from forestsearch root. Set numerical library threads before starting R;
# for example see the invocation in example.R and the report.
args <- commandArgs(trailingOnly = TRUE)
workers <- if (length(args)) as.integer(args[1L]) else 1L
stopifnot(workers >= 1L)
pkgload::load_all(".", quiet = TRUE)
source("development_experimental/mr_exp_application_precision.R")
study <- "development_experimental/learner_ci_2026-12-03/application_precision_2026-12-04"
out <- file.path(study, "results")
checkpoint <- if (length(args) >= 2L) args[2L] else "dev/scratch/application_precision_20261204"
fits <- lapply(c(DINA = "DINA", GRF = "GRF"), function(id)
  readRDS(file.path(study, "inputs", paste0(id, ".rds"))))
groups <- c(DINA = 1L, GRF = 2L)
master <- 20261204L
write_table <- function(rows, name) {
  path <- file.path(out, name)
  tmp <- tempfile(pattern = ".precision-table-", tmpdir = out)
  on.exit(unlink(tmp))
  write.csv(rows, tmp, row.names = FALSE, na = "")
  stopifnot(file.rename(tmp, path))
}
manifest <- do.call(rbind, lapply(names(fits), function(id) {
  streams <- mr_exp_precision_streams(master, groups[[id]])
  do.call(rbind, lapply(seq_along(streams), function(rep) {
    data.frame(fit = id, rep, role = if (rep == 9L) "reporting" else "diagnostic",
               master_seed = master, stream_group = groups[[id]], component = names(streams[[rep]]),
               state = unname(vapply(streams[[rep]], paste, collapse = " ", FUN.VALUE = "")))
  }))
}))
write_table(manifest, "stream_manifest.csv")
start <- Sys.time()
result <- mr_exp_precision_study(fits, groups, workers, checkpoint, master)
elapsed <- as.numeric(difftime(Sys.time(), start, units = "secs"))
write_table(result$chains, "chains.csv")
write_table(result$precision, "precision.csv")
other_endpoints <- c("upper_95", "lower_95_two_sided", "upper_95_two_sided")
other_precision <- lapply(other_endpoints, function(endpoint) {
  cbind(endpoint, mr_exp_precision_summary(result$chains, endpoint), row.names = NULL)
})
write_table(do.call(rbind, other_precision), "other_endpoint_precision.csv")
write_table(result$parents, "parent_counts.csv")
final <- do.call(rbind, unname(lapply(result$final, "[[", "intervals")))
write_table(final, "final_intervals.csv")
for (id in names(fits)) {
  r <- result$final[[id]]
  mr_exp_precision_atomic(list(analysis = r$analysis, intervals = r$intervals,
    precision = result$precision[result$precision$fit == id, ],
    reporting_rung = result$selected[[id]], streams = result$streams[[id]][[9L]],
    provenance = result$provenance[[id]], checkpoint_key = r$key,
    computed_with = r$computed_with),
    file.path(out, paste0("final_", id, ".rds")))
}
timing <- data.frame(start = format(start, tz = "UTC", usetz = TRUE),
                     end = format(Sys.time(), tz = "UTC", usetz = TRUE), elapsed,
                     workers, host = unname(Sys.info()["nodename"]),
                     openblas = Sys.getenv("OPENBLAS_NUM_THREADS"), omp = Sys.getenv("OMP_NUM_THREADS"))
write_table(timing, if (file.exists(file.path(out, "run.csv"))) "resume.csv" else "run.csv")
print(result$selected)
