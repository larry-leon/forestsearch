# Reproducer R2 (Block E, E10b / E11a): Simultaneous and MR-simultaneous are
# unavailable for the complement target, with no reason, whenever ANY family
# member's induced complement has a non-finite coefficient or scale -- even
# when the selected subgroup's own complement is fitted. fs_ff_simultaneous()
# computes one critical value over the whole complement family and returns NA
# limits (critical$available = FALSE) without a reason column; the route's
# four rows for the complement are available.
# Data: a block z with no treated-arm events (d1.min = 0, so its complement
# candidate !{z} enters the family; the complement of !{z} is z itself).
LIB <- path.expand("~/R/fs-mr-dev/44a7c2c40f02")
suppressPackageStartupMessages(library(forestsearch, lib.loc = LIB))
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")  # the kind in force when Block E drew these data
set.seed(12L); n <- 400L
blk <- function(n, i) as.integer(seq_len(n) %in% i)
d <- data.frame(id = seq_len(n), tr = rep(0:1, length.out = n))
d$z <- blk(n, 1:100)
for (v in paste0("c", 1:3)) d[[v]] <- stats::rbinom(n, 1, 0.5)
d$time <- stats::rexp(n, 0.1); d$ev <- as.integer(d$time < 15); d$time <- pmin(d$time, 15)
d$ev[d$z == 1 & d$tr == 1] <- 0L
RNGkind("L'Ecuyer-CMRG"); set.seed(1L)
star <- matrix(rnorm(n * 200), n)
res <- suppressWarnings(suppressMessages(mr_exp_forestsearch_ci(d,
  outcome.name = "time", event.name = "ev", treat.name = "tr", id.name = "id",
  confounders.name = c("z", "c1", "c2", "c3"), n.min = 60, d0.min = 5, d1.min = 0, maxk = 2,
  hr.threshold = 1, hr.consistency = 1, pconsistency.threshold = 0.9, stop_threshold = NULL, quiet = TRUE,
  subgroup_method = "consistency", sg_focus = "maxeffCons", consistency_method = "resample",
  use_grf = FALSE, use_lasso = FALSE, is.RCT = TRUE, seedit = 1L,
  mr_inference_args = list(draws = 500L), calibration = list(star = star, inner_draws = 50L),
  parallel_args = list(plan = "sequential"))))
fit <- res$calibration$fit; w <- res$calibration$winner
cat("winner:", fit$labels[w], " beta_comp / se_comp of the winner:", fit$beta_comp[w], fit$se_comp[w], "\n")
bad <- which(!is.finite(fit$se_comp) | !is.finite(fit$beta_comp))
cat("family members with a non-finite complement:", paste(fit$labels[bad], collapse = ", "), "\n")
print(res$intervals[, c("target", "method", "estimate", "lower_95_two_sided", "upper_95_two_sided", "available", "reason")])
sim <- fs_ff_simultaneous(res, star)
print(sim$critical)
print(sim$intervals[, c("target", "method", "estimate", "lower_95_two_sided", "upper_95_two_sided")])
cat("reason column in fs_ff_simultaneous() intervals:", "reason" %in% names(sim$intervals), "\n")
