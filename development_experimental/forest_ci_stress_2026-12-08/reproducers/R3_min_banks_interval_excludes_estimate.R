# Reproducer R3 (Block E, E8): with the minimum bank sizes the route accepts
# (observed 2, outer 20, inner 2), GBSG at the Table 4 forest settings returns
# all 12 rows "available", but the complement's calibrated intervals (MR-IJ and
# MR-SE calibrated) do not contain their estimate: every studentized root is
# negative, so lower_95 = mr - s * q(0.95) lies above mr. K5 (lower <= estimate
# <= upper) fails; nothing marks the rows.
LIB <- path.expand("~/R/fs-mr-dev/44a7c2c40f02")
suppressPackageStartupMessages(library(forestsearch, lib.loc = LIB))
df <- survival::gbsg
df <- transform(df, id = seq_len(nrow(df)), time_months = rfstime / 30.4375, grade3 = ifelse(grade == "3", 1, 0))
n <- nrow(df)
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection"); set.seed(8316951L)
s1 <- parallel::nextRNGSubStream(.Random.seed); s2 <- parallel::nextRNGSubStream(s1); s3 <- parallel::nextRNGSubStream(s2)
draw <- function(st, B) { assign(".Random.seed", st, envir = .GlobalEnv); matrix(rnorm(n * B), n, B) }
banks <- list(observed = draw(s1, 2L), star = draw(s2, 20L), inner = draw(s3, 2L))
res <- suppressMessages(mr_exp_forestsearch_ci(df,
  outcome.name = "time_months", event.name = "status", treat.name = "hormon", id.name = "id", is.RCT = TRUE,
  est.scale = "hr", confounders.name = c("age", "meno", "size", "grade3", "nodes", "pgr", "er"),
  conf.cont_jcuts = list(er = 10, pgr = 10), conf_force = c("er <= 0", "pgr <= 0"),
  n.min = 60, d0.min = 10, d1.min = 10, maxk = 2, hr.threshold = 1, stop_threshold = NULL, seedit = 8316951L,
  quiet = TRUE, subgroup_method = "consistency", sg_focus = "maxeffCons", consistency_method = "resample",
  hr.consistency = 1, pconsistency.threshold = 0.90, pconsistency.digits = 2,
  mr_inference_args = list(multiplier = "gaussian", draws = 2L, seed = 8316951L, include_complement = TRUE),
  calibration = list(outer_draws = 20L, inner_draws = 2L, seed = 8316951L, observed_bank = banks$observed,
                     star = banks$star, inner = banks$inner),
  parallel_args = list(plan = "sequential")))
iv <- res$intervals
iv$contains_estimate <- iv$lower_95_two_sided <= iv$estimate & iv$estimate <= iv$upper_95_two_sided &
  iv$lower_95 <= iv$estimate & iv$estimate <= iv$upper_95
print(iv[, c("target", "method", "estimate", "lower_95", "upper_95", "lower_95_two_sided", "upper_95_two_sided", "available", "contains_estimate")])
print(res$calibration$quantiles)
