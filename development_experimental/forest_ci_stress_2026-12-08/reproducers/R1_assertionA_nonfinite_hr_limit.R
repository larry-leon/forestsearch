# Reproducer R1 (Block E, E10a): an unnamed error from the route's Assertion A.
# A candidate whose block has monotone partial likelihood (every treated event
# precedes every control event in the block) passes the native search with a
# non-finite hazard-ratio limit. In mr_exp_exact_forest_ci(), Assertion A's
# rel() comparison of the survivors' HR / L(HR) / U(HR) then yields NA and
# `if (... || !rel(...) ...)` stops with "missing value where TRUE/FALSE needed"
# -- not a refusal, mismatch or unreplayable condition.
# Run from anywhere: Rscript R1_assertionA_nonfinite_hr_limit.R
LIB <- path.expand("~/R/fs-mr-dev/44a7c2c40f02")
suppressPackageStartupMessages(library(forestsearch, lib.loc = LIB))
set.seed(10L); n <- 400L
blk <- function(n, i) as.integer(seq_len(n) %in% i)
d <- data.frame(id = seq_len(n), tr = rep(0:1, length.out = n))
d$m <- blk(n, 1:100)
for (v in paste0("c", 1:3)) d[[v]] <- stats::rbinom(n, 1, 0.5)
d$time <- stats::rexp(n, 0.1); d$ev <- as.integer(d$time < 15); d$time <- pmin(d$time, 15)
inm <- which(d$m == 1)
t1 <- inm[d$tr[inm] == 1]; t0 <- inm[d$tr[inm] == 0]
d$time[t1] <- seq(0.1, 2, length.out = length(t1)); d$ev[t1] <- 1L
d$time[t0] <- seq(3, 14, length.out = length(t0)); d$ev[t0] <- rep(c(1L, 0L), length.out = length(t0))
r <- tryCatch(suppressWarnings(suppressMessages(mr_exp_forestsearch_ci(d,
  outcome.name = "time", event.name = "ev", treat.name = "tr", id.name = "id",
  confounders.name = c("m", "c1", "c2", "c3"), n.min = 60, d0.min = 10, d1.min = 10, maxk = 1,
  hr.threshold = 1, hr.consistency = 1, pconsistency.threshold = 0.9, stop_threshold = NULL, quiet = TRUE,
  subgroup_method = "consistency", sg_focus = "maxeffCons", consistency_method = "resample",
  use_grf = FALSE, use_lasso = FALSE, is.RCT = TRUE, seedit = 1L,
  mr_inference_args = list(draws = 200L), calibration = list(outer_draws = 20L, inner_draws = 2L),
  parallel_args = list(plan = "sequential")))), error = function(e) e)
cat("class:", class(r), "\nmessage:", conditionMessage(r), "\n")
# The native search alone completes; the survivor table shows the non-finite limit:
fs <- suppressWarnings(suppressMessages(forestsearch(d, outcome.name = "time", event.name = "ev", treat.name = "tr",
  id.name = "id", confounders.name = c("m", "c1", "c2", "c3"), n.min = 60, d0.min = 10, d1.min = 10, maxk = 1,
  hr.threshold = 1, hr.consistency = 1, pconsistency.threshold = 0.9, stop_threshold = NULL, quiet = TRUE,
  sg_focus = "maxeffCons", use_grf = FALSE, use_lasso = FALSE, is.RCT = TRUE, seedit = 1L,
  parallel_args = list(plan = "sequential"))))
print(as.data.frame(fs$find.grps$out.found$hr.subgroups)[, c("grp", "K", "n", "E", "d1", "HR", "L(HR)", "U(HR)")])
