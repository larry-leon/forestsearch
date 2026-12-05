# Source this file in an R session with the experimental forestsearch package installed.
# Each call below fits one method. Sourcing the file alone only defines the examples.
#   ans <- gbsg_example("forest")
#   ans <- gbsg_example("DINA")
#   ans <- gbsg_example("GRF")
#   forestsearch::mr_exp_summary(ans, requested_interval = "two-sided")$intervals
#   ans$intervals                 # Working-scale estimates, bounds, availability and reasons
#
# Examples run sequentially by default. To dispatch calibration parents in parallel,
# supply parallel_args = list(plan = "multisession", workers = 70L, show_message = FALSE).
# The fixed 70-worker verification, including native GRF thread settings, uses run.sh.
gbsg_example <- function(method, parallel_args = list(plan = "sequential", workers = 1L, show_message = FALSE)) {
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
                             multiplier = "gaussian", draws = 5000L,
                             seed = seed, include_complement = TRUE),
    calibration = list(outer_draws = 1000L, inner_draws = 500L, seed = seed),
    parallel_args = parallel_args)
  identifier <- switch(match.arg(method, c("forest", "DINA", "GRF")),
    forest = list(subgroup_method = "consistency", sg_focus = "maxeffCons",
                  consistency_method = "resample", hr.consistency = 1,
                  pconsistency.threshold = 0.90, pconsistency.digits = 2),
    DINA = list(subgroup_method = "dina", sg_focus = "eff", dina_select_statistic = "effect"),
    GRF = list(subgroup_method = "grf", sg_focus = "eff", grf_selection = "frontier",
               grf_select_statistic = "effect", grf_depth = 2L, dmin.grf = 0))
  do.call(forestsearch::mr_exp_forestsearch_ci, c(common, identifier))
}
