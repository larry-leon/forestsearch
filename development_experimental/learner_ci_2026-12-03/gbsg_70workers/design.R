# Standalone preparation from the source article, vignettes/articles/gbsg-table1.qmd.
# Each native options list includes the full trial in its original row order.
gbsg_design <- function() {
  df <- survival::gbsg
  df <- within(df, {
    id <- seq_len(nrow(df))
    time_months <- rfstime / 30.4375
    grade3 <- ifelse(grade == "3", 1, 0)
  })
  variables <- c("age", "meno", "size", "grade3", "nodes", "pgr", "er")
  stopifnot(nrow(df) == 686L, sum(df$status) == 299L, sum(df$hormon == 1) == 246L,
            all(df$hormon %in% 0:1), all(df$status %in% 0:1), !anyDuplicated(df$id),
            !anyNA(df[c("id", "time_months", "status", "hormon", variables)]))

  seed <- 8316951L
  pool <- list(plan = "multisession", workers = 70L, show_message = FALSE)
  calibration <- list(outer_draws = 1000L, inner_draws = 500L, seed = seed)
  common <- list(
    df.analysis = df, outcome.name = "time_months", event.name = "status",
    treat.name = "hormon", id.name = "id", confounders.name = variables,
    is.RCT = TRUE, est.scale = "hr", seedit = seed,
    conf.cont_jcuts = list(er = 10, pgr = 10), conf_force = c("er <= 0", "pgr <= 0"),
    n.min = 60, d0.min = 10, d1.min = 10, maxk = 2, hr.threshold = 1,
    stop_threshold = NULL, mr_inference = TRUE,
    mr_inference_args = list(ci_method = "ij", ij_residual = "two_term",
                             multiplier = "gaussian", draws = 5000L, seed = seed,
                             include_complement = TRUE),
    quiet = TRUE, parallel_args = pool
  )
  identifiers <- list(
    forest = list(subgroup_method = "consistency", sg_focus = "maxeffCons",
                  consistency_method = "resample", hr.consistency = 1,
                  pconsistency.threshold = 0.90, pconsistency.digits = 2),
    DINA = list(subgroup_method = "dina", sg_focus = "eff", dina_select_statistic = "effect"),
    GRF = list(subgroup_method = "grf", sg_focus = "eff", grf_selection = "frontier",
               grf_select_statistic = "effect", grf_depth = 2L, dmin.grf = 0.0)
  )
  options <- lapply(identifiers, function(method) c(common, method))
  list(data = df, options = options, calibration = calibration, parallel_args = pool)
}
