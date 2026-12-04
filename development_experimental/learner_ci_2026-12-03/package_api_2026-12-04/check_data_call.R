# Rscript --vanilla check_data_call.R <installed-library> <Cox-inputs-dir> <output-CSV>
# Exercise data-frame dispatch with the original native learned objects.
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
.libPaths(c(normalizePath(args[1L]), .libPaths()))
library(forestsearch)
ns <- asNamespace("forestsearch")
stopifnot(identical(normalizePath(find.package("forestsearch")),
                    normalizePath(file.path(args[1L], "forestsearch"))))
for (f in c("dina", "grf.subg.harm.survival")) {
  trace(f, tracer = quote(stop("Unexpected learner refit")), print = FALSE, where = ns)
}
common <- c("df.analysis", "outcome_type", "outcome.name", "event.name", "treat.name",
            "id.name", "sg_focus", "hr.threshold", "quiet", "parallel_args",
            "mr_inference_args", "subgroup_method", "confounders.name", "n.min", "seedit")
fields <- c("estimate", "lower_95", "upper_95", "lower_95_two_sided", "upper_95_two_sided")
checked <- lapply(c("DINA", "GRF"), function(id) {
  saved <- readRDS(file.path(args[2L], paste0(id, ".rds")))
  original <- saved$analysis
  native_args <- original$args_call_all
  extra <- if (id == "DINA") "dina_args" else
    c("dmin.grf", "frac.tau", "grf_selection", "grf_select_statistic")
  opts <- native_args[c(common, extra)]
  reuse <- paste0(tolower(id), "_res")
  opts[[reuse]] <- original[[reuse]]
  stopifnot(length(opts[[reuse]]) > 0L)
  opts$calibration <- list(outer_draws = 96L, inner_draws = 80L, seed = 711L)
  set.seed(47)
  before <- .Random.seed
  result <- do.call(mr_exp_forestsearch_ci, opts)
  err <- max(abs(as.matrix(result$intervals[fields]) - as.matrix(saved$intervals[fields])),
             na.rm = TRUE)
  stopifnot(identical(result$analysis$sg.harm, original$sg.harm),
            identical(result$members, saved$members), identical(result$subject_id, saved$subject_id),
            identical(result$intervals[c("target","method","available")],
                      saved$intervals[c("target","method","available")]),
            identical(is.na(result$intervals[fields]), is.na(saved$intervals[fields])),
            err < 1e-11, identical(before, .Random.seed))
  data.frame(learner = id, targets_methods = nrow(result$intervals),
             numeric_fields = nrow(result$intervals) * length(fields), max_abs_error = err,
             memberships_match = TRUE, caller_rng_preserved = TRUE, learner_refits = 0L)
})
out <- do.call(rbind, checked)
print(out)
write.csv(out, args[3L], row.names = FALSE)
