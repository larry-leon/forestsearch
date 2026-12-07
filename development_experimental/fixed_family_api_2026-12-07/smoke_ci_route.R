# Smoke check (not one of C1-C8): fs_ff_simultaneous() on a mr_exp_forestsearch_ci()
# result, the Table 3 route (D7). Forest maxeffCons on survival::gbsg with small
# banks; the first-level bank is supplied so F5 can reuse it. Compares the
# critical values with six_sim() on the calibration fit's columns.
#   Rscript development_experimental/fixed_family_api_2026-12-07/smoke_ci_route.R <library>
args <- commandArgs(TRUE)
.libPaths(c(normalizePath(args[1]), .libPaths()))
library(forestsearch)
ref <- new.env()
sys.source("development_experimental/cox_six_screened_2026-12-03/clinical.R", envir = ref)
df <- survival::gbsg
df <- transform(df, id = seq_len(nrow(df)), time_months = rfstime / 30.4375,
                grade3 = ifelse(grade == "3", 1, 0))
set.seed(20261207)
star <- matrix(rnorm(nrow(df) * 50), nrow(df), 50)
t0 <- proc.time()[3]
ans <- mr_exp_forestsearch_ci(df.analysis = df, outcome.name = "time_months", event.name = "status",
  treat.name = "hormon", id.name = "id", is.RCT = TRUE, est.scale = "hr",
  confounders.name = c("age", "meno", "size", "grade3", "nodes", "pgr", "er"),
  conf.cont_jcuts = list(er = 10, pgr = 10), conf_force = c("er <= 0", "pgr <= 0"),
  n.min = 60, d0.min = 10, d1.min = 10, maxk = 2, hr.threshold = 1,
  stop_threshold = NULL, seedit = 8316951L, quiet = TRUE, mr_inference = TRUE,
  mr_inference_args = list(ci_method = "ij", ij_residual = "two_term", multiplier = "gaussian",
                           draws = 200L, seed = 8316951L, include_complement = TRUE),
  calibration = list(star = star, inner_draws = 50L, seed = 8316951L),
  subgroup_method = "consistency", sg_focus = "maxeffCons", consistency_method = "resample",
  hr.consistency = 1, pconsistency.threshold = 0.90, pconsistency.digits = 2,
  parallel_args = list(plan = "sequential", workers = 1L, show_message = FALSE))
fit <- ans$calibration$fit
stopifnot(identical(rownames(fit$Psi), NULL) || identical(rownames(fit$Psi), as.character(ans$subject_id)))
# The supplied bank is in clinical subject order, which is the data order here.
stopifnot(identical(as.character(ans$subject_id), as.character(seq_len(nrow(df)))) ||
          identical(as.character(ans$subject_id), rownames(df)))
sim <- fs_ff_simultaneous(ans, star)
G <- length(fit$beta_sub)
ok <- identical(unname(unlist(sim$critical[1, c("c_L", "c_U", "c_2")])), ref$six_sim(fit$Psi[, seq_len(G)], star)) &&
      identical(unname(unlist(sim$critical[2, c("c_L", "c_U", "c_2")])), ref$six_sim(fit$Psi[, G + seq_len(G)], star)) &&
      identical(sim$intervals$estimate[sim$intervals$method == "MR-simultaneous"],
                with(ans$intervals, estimate[method == "Original normal MR-IJ"][
                  match(c("selected", "complement"), target[method == "Original normal MR-IJ"])])) &&
      all(is.finite(as.matrix(sim$intervals[, c("lower_95", "upper_95")])))
print(sim$critical); print(sim$intervals[, c("target", "method", "estimate", "lower_95", "upper_95")])
cat(sprintf("G = %d, winner = %d (%s), %.1f s; smoke %s\n", G, sim$selected_index,
            fit$labels[[sim$selected_index]], proc.time()[3] - t0, if (ok) "PASS" else "FAIL"))
stopifnot(ok)
