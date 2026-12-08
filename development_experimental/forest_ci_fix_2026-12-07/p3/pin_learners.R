# Phase 3 test 7: DINA and GRF values pinned from the reference build.
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript pin_learners.R ~/R/fs-mr-dev/d7273caf1919 > pin_ref.log
# pin_g2.log is the same script on the Phase 2 build (identical apart from timing).
args <- commandArgs(TRUE)
lib <- normalizePath(args[1])
.libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages(library(forestsearch, lib.loc = lib))
stopifnot(startsWith(normalizePath(find.package("forestsearch")), lib))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
df <- survival::gbsg
df <- transform(df, id = seq_len(nrow(df)), time_months = rfstime / 30.4375,
                grade3 = ifelse(grade == "3", 1, 0))
seed <- 8316951L
common <- list(
  df.analysis = df, outcome.name = "time_months", event.name = "status",
  treat.name = "hormon", id.name = "id", is.RCT = TRUE, est.scale = "hr",
  confounders.name = c("age", "meno", "size", "grade3", "nodes", "pgr", "er"),
  conf.cont_jcuts = list(er = 10, pgr = 10), conf_force = c("er <= 0", "pgr <= 0"),
  n.min = 60, d0.min = 10, d1.min = 10, maxk = 2, hr.threshold = 1,
  stop_threshold = NULL, seedit = seed, quiet = TRUE, mr_inference = TRUE,
  mr_inference_args = list(ci_method = "ij", ij_residual = "two_term",
                           multiplier = "gaussian", draws = 200L,
                           seed = seed, include_complement = TRUE),
  calibration = list(outer_draws = 20L, inner_draws = 20L, seed = seed),
  parallel_args = list(plan = "sequential", workers = 1L, show_message = FALSE))
ids <- list(
  DINA = list(subgroup_method = "dina", sg_focus = "eff", dina_select_statistic = "effect"),
  GRF = list(subgroup_method = "grf", sg_focus = "eff", grf_selection = "frontier",
             grf_select_statistic = "effect", grf_depth = 2L, dmin.grf = 0))
for (m in names(ids)) {
  t0 <- proc.time()[[3]]
  r <- suppressMessages(do.call(mr_exp_forestsearch_ci, c(common, ids[[m]])))
  iv <- r$intervals
  cat(m, "time", round(proc.time()[[3]] - t0, 1), "selected", length(r$members$selected),
      "rule", paste(r$analysis$sg.harm, collapse = " & "), "\n")
  print(iv[, c("target", "method", "available")])
  for (col in c("estimate", "lower_95_two_sided", "upper_95_two_sided"))
    cat(col, "= c(", paste(sprintf("%.17g", iv[[col]]), collapse = ", "), ")\n")
  cat("target = c(", paste(sprintf('"%s"', iv$target), collapse = ", "), ")\n")
  cat("method = c(", paste(sprintf('"%s"', iv$method), collapse = ", "), ")\n")
}
