# Reproducer R4 (Block E, E7): a logical covariate. GBSG at the Table 4 forest
# settings with grade3 stored as logical (TRUE/FALSE) instead of 0/1. The
# native forestsearch() returns a bare list (sg.harm, args_call_all,
# error_log) rather than a "forestsearch" object; mr_exp_forestsearch_ci()
# reports this as class mr_exp_forest_mismatch "The native search did not
# complete its candidate enumeration." -- not a refusal naming the covariate type.
LIB <- path.expand("~/R/fs-mr-dev/44a7c2c40f02")
suppressPackageStartupMessages(library(forestsearch, lib.loc = LIB))
df <- survival::gbsg
df <- transform(df, id = seq_len(nrow(df)), time_months = rfstime / 30.4375, grade3 = grade == "3")
opts <- list(outcome.name = "time_months", event.name = "status", treat.name = "hormon", id.name = "id", is.RCT = TRUE,
  est.scale = "hr", confounders.name = c("age", "meno", "size", "grade3", "nodes", "pgr", "er"),
  conf.cont_jcuts = list(er = 10, pgr = 10), conf_force = c("er <= 0", "pgr <= 0"),
  n.min = 60, d0.min = 10, d1.min = 10, maxk = 2, hr.threshold = 1, stop_threshold = NULL, seedit = 8316951L,
  quiet = TRUE, subgroup_method = "consistency", sg_focus = "maxeffCons", consistency_method = "resample",
  hr.consistency = 1, pconsistency.threshold = 0.90, pconsistency.digits = 2)
r <- tryCatch(suppressMessages(do.call(mr_exp_forestsearch_ci, c(list(df), opts, list(
  mr_inference_args = list(draws = 20L), calibration = list(outer_draws = 20L, inner_draws = 2L),
  parallel_args = list(plan = "sequential"))))), error = function(e) e)
cat("route:", paste(class(r), collapse = "/"), "--", conditionMessage(r), "\n")
fs <- suppressMessages(do.call(forestsearch, c(list(df), opts, list(parallel_args = list(plan = "sequential")))))
cat("native result class:", class(fs), "; names:", paste(names(fs), collapse = ", "), "\n")
str(fs$error_log, max.level = 2)
