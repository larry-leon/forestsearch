# Gate G2.2 / V5: DINA and GRF through mr_exp_forestsearch_ci() with the Table 4
# settings of development_experimental/learner_ci_2026-12-03/three_method_installed_ci/examples.R
# (gbsg_example()), with small banks: observed 500, outer 50, inner 50, sequential.
# Also one saved-fit call per identifier (its native fit, calibration only).
#   OMP_NUM_THREADS=1 ... R_LIBS=<lib> Rscript .../g2_dina_grf.R <library> <out.rds>
args <- commandArgs(TRUE)
lib <- normalizePath(args[1]); out <- args[2]
.libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages(library(forestsearch, lib.loc = lib))
stopifnot(startsWith(normalizePath(find.package("forestsearch")), lib))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
df <- survival::gbsg
df <- transform(df, id = seq_len(nrow(df)), time_months = rfstime / 30.4375,
                grade3 = ifelse(grade == "3", 1, 0))
seed <- 8316951L
seq_args <- list(plan = "sequential", workers = 1L, show_message = FALSE)
common <- list(
  df.analysis = df, outcome.name = "time_months", event.name = "status",
  treat.name = "hormon", id.name = "id", is.RCT = TRUE, est.scale = "hr",
  confounders.name = c("age", "meno", "size", "grade3", "nodes", "pgr", "er"),
  conf.cont_jcuts = list(er = 10, pgr = 10), conf_force = c("er <= 0", "pgr <= 0"),
  n.min = 60, d0.min = 10, d1.min = 10, maxk = 2, hr.threshold = 1,
  stop_threshold = NULL, seedit = seed, quiet = TRUE, mr_inference = TRUE,
  mr_inference_args = list(ci_method = "ij", ij_residual = "two_term",
                           multiplier = "gaussian", draws = 500L,
                           seed = seed, include_complement = TRUE),
  calibration = list(outer_draws = 50L, inner_draws = 50L, seed = seed),
  parallel_args = seq_args)
identifiers <- list(
  DINA = list(subgroup_method = "dina", sg_focus = "eff", dina_select_statistic = "effect"),
  GRF = list(subgroup_method = "grf", sg_focus = "eff", grf_selection = "frontier",
             grf_select_statistic = "effect", grf_depth = 2L, dmin.grf = 0))
out_list <- list()
for (m in names(identifiers)) {
  t0 <- proc.time()[[3]]
  newdata <- suppressMessages(do.call(mr_exp_forestsearch_ci, c(common, identifiers[[m]])))
  saved <- suppressMessages(mr_exp_forestsearch_ci(newdata$analysis,
    calibration = list(outer_draws = 50L, inner_draws = 50L, seed = seed + 1L),
    parallel_args = seq_args))
  message(m, ": ", round(proc.time()[[3]] - t0, 1), " s; available new-data rows ",
          sum(newdata$intervals$available), "/", nrow(newdata$intervals),
          "; saved-fit rows ", sum(saved$intervals$available), "/", nrow(saved$intervals))
  out_list[[m]] <- list(newdata = unclass(newdata), saved_fit = unclass(saved))
}
saveRDS(list(results = out_list, library = lib), out)
