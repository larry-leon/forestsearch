# Exact native replay on the forest-search route of mr_exp_forestsearch_ci()
# for binary outcomes, OR / RR / RD
# (dev/tasks/TASK_forestsearch_binary_exact_route_v01.md, Stage 1, gate G1.2).
#
# The route asserts, on every call, that its enumeration reproduces the native
# filter tallies and effect-screen survivors (Assertion A) and that, at zero
# perturbation, it admits exactly the native consistency passers with their
# rounded Pcons and selects the native winner (Assertion B). These tests add:
# agreement of the vectorized rule with the literal native pipeline at
# perturbed states, the working-scale estimate against a direct
# treatment-only fit, the edge cases, and the refusals.

binary_engine <- function() environment(mr_exp_forestsearch_ci)

actg175_binary <- function() {
  d <- speff2trial::ACTG175
  d <- d[d$arms %in% c(1, 3) & !is.na(d$cd420), ]
  d$treat <- as.integer(d$arms == 1)
  d$y_neg <- 1L - as.integer(d$cd420 > d$cd40)
  d$id <- seq_len(nrow(d))
  rownames(d) <- NULL
  d
}

actg175_binary_args <- function(measure, adverse = TRUE) {
  ratio <- measure %in% c("OR", "RR")
  list(outcome.name = "y_neg", treat.name = "treat", id.name = "id", is.RCT = TRUE,
       confounders.name = c("age", "preanti", "wtkg", "karnof", "cd40", "cd80",
                            "hemo", "homo", "drugs", "race", "gender", "symptom"),
       conf.cont_jcuts = list(cd40 = 10, wtkg = 10),
       outcome_type = "binary", effect_measure = measure, adverse_outcome = adverse,
       n.min = 60, d0.min = 10, d1.min = 10, maxk = 2,
       hr.threshold = if (ratio) 1 else 0, hr.consistency = if (ratio) 1 else 0,
       stop_threshold = NULL, seedit = 8316951L, quiet = TRUE,
       subgroup_method = "consistency", sg_focus = "maxeffCons",
       consistency_method = "resample", pconsistency.threshold = 0.90,
       pconsistency.digits = 2, use_lasso = FALSE, use_grf = FALSE)
}

run_binary_route <- function(d, args, draws = 100L, outer = 20L, inner = 10L) {
  suppressMessages(suppressWarnings(do.call(mr_exp_forestsearch_ci, c(list(d), args, list(
    mr_inference_args = list(multiplier = "gaussian", draws = draws, seed = 8316951L,
                             include_complement = TRUE),
    calibration = list(outer_draws = outer, inner_draws = inner, seed = 8316951L),
    parallel_args = list(plan = "sequential", workers = 1L, show_message = FALSE))))))
}

# Treatment-only fit of one membership: the native glm (logit, log-binomial
# with Poisson fallback, identity-binomial), as .consistency_glm_pieces() fits it.
glm_fit <- function(d, rows, measure, adverse = TRUE) {
  x <- d[rows, c("y_neg", "treat")]
  if (!adverse) x$y_neg <- 1L - x$y_neg
  f <- suppressWarnings(switch(measure,
    OR = stats::glm(y_neg ~ treat, data = x, family = stats::binomial("logit")),
    RR = tryCatch(stats::glm(y_neg ~ treat, data = x, family = stats::binomial("log"),
                             start = c(log(max(mean(x$y_neg), 0.01)), 0)),
                  error = function(e) stats::glm(y_neg ~ treat, data = x, family = stats::poisson("log"))),
    RD = stats::glm(y_neg ~ treat, data = x, family = stats::binomial("identity"),
                    start = c(mean(x$y_neg[x$treat == 0]),
                              mean(x$y_neg[x$treat == 1]) - mean(x$y_neg[x$treat == 0])))))
  unname(stats::coef(f)[["treat"]])
}

# Closed form of the same saturated two-arm contrast. glm() reaches it only to
# its convergence tolerance (epsilon = 1e-8), so this is compared at 1e-6.
direct_fit <- function(d, rows, measure, adverse = TRUE) {
  x <- d[rows, ]
  y <- if (adverse) x$y_neg else 1L - x$y_neg
  p0 <- mean(y[x$treat == 0]); p1 <- mean(y[x$treat == 1])
  switch(measure,
    OR = stats::qlogis(p1) - stats::qlogis(p0),
    RR = log(p1 / p0),
    RD = p1 - p0)
}

# Vectorized rule against the literal native pipeline at S perturbed states.
literal_agreement <- function(r, S = 300L, seed = 20261212L) {
  engine <- binary_engine()
  P <- environment(r$calibration$selector)$P
  fit <- r$calibration$fit
  G <- P$G
  old <- RNGkind(); on.exit(RNGkind(old[1], old[2], old[3]), add = TRUE)
  set.seed(seed)
  Z <- matrix(stats::rnorm(nrow(fit$Psi) * S), ncol = S)
  beta <- fit$beta_sub + crossprod(fit$Psi[, seq_len(G), drop = FALSE], Z)
  rule <- engine$mr_exp_exact_rule(beta, P)
  literal <- vapply(seq_len(S), function(s) engine$mr_exp_exact_literal(P, beta[, s]), 1L)
  list(rule = rule, literal = literal)
}

test_that("binary route: OR, RR and RD on ACTG175 replay the native search exactly", {
  skip_on_cran()
  skip_if_not_installed("speff2trial")
  d <- actg175_binary()
  for (m in c("OR", "RR", "RD")) {
    r <- run_binary_route(d, actg175_binary_args(m))
    fam <- r$calibration$family
    # Assertions A and B ran and passed inside the route.
    expect_identical(fam$assertions$A, "passed", info = m)
    expect_identical(fam$assertions$B, "passed", info = m)
    expect_identical(fam$family_size, 2584L, info = m)
    # Settings resolved on the native comparison scale.
    expect_true(isTRUE(environment(r$calibration$selector)$P$additive), info = m)
    expect_equal(fam$settings$comparison_threshold, 0, tolerance = 1e-12, info = m)
    expect_equal(fam$settings$gate_threshold, 0, tolerance = 1e-12, info = m)
    # Selected membership is the native winner's.
    native <- which(r$analysis$grp.consistency$sg.harm.id == 1L)
    expect_identical(sort(r$members$selected), sort(native), info = m)
    expect_identical(unname(r$analysis$sg.harm), c("!{cd40 <= 380}", "!{wtkg <= 86}"), info = m)
    # All eight rows, on the working scale.
    expect_true(all(r$intervals$available), info = m)
    iv <- r$intervals
    un <- iv[iv$method == "Naive unadjusted", ]
    for (tg in c("selected", "complement")) {
      rows <- r$members[[tg]]
      expect_equal(un$estimate[un$target == tg], glm_fit(d, rows, m), tolerance = 1e-8, info = paste(m, tg))
      expect_equal(un$estimate[un$target == tg], direct_fit(d, rows, m), tolerance = 1e-6, info = paste(m, tg))
    }
    expect_identical(r$calibration$fit$log_scale, m %in% c("OR", "RR"), info = m)
    # Rule = literal native pipeline at perturbed states.
    ag <- literal_agreement(r)
    expect_identical(ag$rule, ag$literal, info = m)
    expect_gt(length(unique(stats::na.omit(ag$rule))), 1L)
    # Simultaneous rows from the route fit.
    sim <- fs_ff_simultaneous(r, matrix(stats::rnorm(nrow(d) * 20), nrow(d)))
    expect_true(all(is.finite(sim$intervals$lower_95_two_sided) &
                      is.finite(sim$intervals$upper_95_two_sided)), info = m)
  }
})

test_that("binary route: adverse_outcome = FALSE replays the native search (RR)", {
  skip_on_cran()
  skip_if_not_installed("speff2trial")
  d <- actg175_binary()
  r <- run_binary_route(d, actg175_binary_args("RR", adverse = FALSE))
  fam <- r$calibration$family
  expect_identical(fam$assertions$A, "passed")
  expect_identical(fam$assertions$B, "passed")
  expect_identical(unname(r$analysis$sg.harm), c("{drugs}", "{gender}"))
  un <- r$intervals[r$intervals$method == "Naive unadjusted", ]
  expect_equal(un$estimate[un$target == "selected"],
               glm_fit(d, r$members$selected, "RR", adverse = FALSE), tolerance = 1e-8)
  expect_equal(un$estimate[un$target == "selected"],
               direct_fit(d, r$members$selected, "RR", adverse = FALSE), tolerance = 1e-6)
  ag <- literal_agreement(r, S = 200L)
  expect_identical(ag$rule, ag$literal)
})

# Small synthetic binary data with one planted edge subgroup (w = 1, rows 1-80).
binary_edge_data <- function(kind, n = 400L, seed = 1L) {
  set.seed(seed)
  d <- data.frame(id = seq_len(n), treat = rep(0:1, length.out = n),
                  x1 = stats::rbinom(n, 1, 0.5), x2 = stats::rbinom(n, 1, 0.5), w = 0L)
  d$y <- stats::rbinom(n, 1, 0.35 + 0.1 * d$treat * d$x1)
  idx <- seq_len(80)
  if (kind == "empty_cell") {
    d$w[idx] <- 1L
    d$y[idx][d$treat[idx] == 0L] <- 0L
  } else if (kind == "n0_lt_3") {
    d$w[idx] <- 1L
    ctrl <- idx[d$treat[idx] == 0L]
    d$treat[ctrl[-(1:2)]] <- 1L
    d$y[ctrl[1:2]] <- c(0L, 1L)
  } else if (kind == "boundary") {
    d$w[idx] <- 1L
    d$y[idx][d$treat[idx] == 1L] <- 1L
  }
  d
}

binary_edge_args <- function(measure, ...) {
  ratio <- measure %in% c("OR", "RR")
  modifyList(list(outcome.name = "y", treat.name = "treat", id.name = "id", is.RCT = TRUE,
    confounders.name = c("x1", "x2", "w"), outcome_type = "binary", effect_measure = measure,
    n.min = 30, d0.min = 0, d1.min = 0, maxk = 2,
    hr.threshold = if (ratio) 1 else 0, hr.consistency = if (ratio) 1 else 0,
    stop_threshold = NULL, seedit = 1L, quiet = TRUE, subgroup_method = "consistency",
    sg_focus = "maxeffCons", consistency_method = "resample", pconsistency.threshold = 0.5,
    pconsistency.digits = 2, use_lasso = FALSE, use_grf = FALSE), list(...))
}

run_edge <- function(d, args) {
  suppressMessages(suppressWarnings(do.call(mr_exp_forestsearch_ci, c(list(d), args, list(
    mr_inference_args = list(multiplier = "gaussian", draws = 50L, seed = 1L, include_complement = TRUE),
    calibration = list(outer_draws = 20L, inner_draws = 5L, seed = 1L),
    parallel_args = list(plan = "sequential", workers = 1L, show_message = FALSE))))))
}

edge_status <- function(r, label) {
  st <- r$calibration$family$status
  st$status_native[st$label == label]
}

test_that("binary route edge cases: empty cell, non-convergence, n0 < 3, boundary RD, m1.threshold", {
  skip_on_cran()
  # Empty OR cell (no control events in w = 1): native status 5, not in the family.
  r <- run_edge(binary_edge_data("empty_cell"), binary_edge_args("OR"))
  expect_identical(r$calibration$family$assertions$A, "passed")
  expect_identical(r$calibration$family$assertions$B, "passed")
  expect_identical(edge_status(r, "q3.1"), 5L)
  expect_identical(r$calibration$family$status$status_floor_off[r$calibration$family$status$label == "q3.1"], 5L)
  ag <- literal_agreement(r, S = 200L)
  expect_identical(ag$rule, ag$literal)

  # Log-binomial at the boundary (every treated subject in w = 1 has the
  # event): the native RR fit does not converge, status 5, replayed.
  r <- run_edge(binary_edge_data("boundary"), binary_edge_args("RR"))
  expect_identical(r$calibration$family$assertions$A, "passed")
  expect_identical(edge_status(r, "q3.1"), 5L)

  # n0 < 3 in a status-7 candidate: the consistency pieces are NULL, the
  # native search would fall back to splitting, and the route refuses.
  expect_error(run_edge(binary_edge_data("n0_lt_3"), binary_edge_args("OR")),
               "fall back to random splitting", class = "mr_exp_forest_unreplayable")

  # RD at the boundary: estimable natively (RD has no existence rule), but the
  # identity-binomial pieces fail -> splitting fallback -> refused.
  expect_error(run_edge(binary_edge_data("boundary"), binary_edge_args("RD")),
               "fall back to random splitting", class = "mr_exp_forest_unreplayable")

  # A finite m1.threshold: m1 is NA for every GLM candidate, so the native
  # consistency stage keeps none and the replay family is empty.
  r <- run_edge(binary_edge_data("none"), binary_edge_args("OR", m1.threshold = 10))
  expect_identical(r$calibration$family$family_size, 0L)
  expect_length(r$members$selected, 0L)
  expect_false(any(r$intervals$available))
})

test_that("binary route refusals: other outcome types and measures", {
  skip_on_cran()
  d <- binary_edge_data("none")
  refused <- function(args, pattern) {
    expect_error(run_edge(d, args), pattern, class = "mr_exp_forest_refusal")
  }
  refused(binary_edge_args("OR", outcome_type = "continuous", effect_measure = NULL), "outcome_type")
  refused(binary_edge_args("OR", outcome_type = "count", effect_measure = NULL), "outcome_type")
  refused(binary_edge_args("IRR"), "effect_measure")
  refused(binary_edge_args("IRD"), "effect_measure")
  refused(binary_edge_args("HR"), "effect_measure")
  refused(binary_edge_args("OR", adjust_covariates = "x1"), "adjust_covariates")
})

test_that("fs_ff_fit checks RR existence on the adverse scale when adverse_outcome = FALSE", {
  d <- data.frame(treat = rep(0:1, each = 20), y = c(rep(0:1, 10), rep(1L, 20)))
  cand <- list(all = seq_len(40))
  spec <- function(adverse) list(outcome_type = "binary", effect_measure = "RR", treat.name = "treat",
                                 outcome.name = "y", adverse_outcome = adverse)
  # Flipped, the treated arm has no events: RR does not exist.
  f <- fs_ff_fit(d, cand, spec(FALSE), include_complement = FALSE, subject_id = seq_len(40))
  expect_match(unname(f$existence[1]), "treated events = 0")
  expect_true(is.na(f$beta_sub[1]))
  # Unflipped, the same data pass the check.
  f <- fs_ff_fit(d, cand, spec(TRUE), include_complement = FALSE, subject_id = seq_len(40))
  expect_identical(unname(f$existence[1]), "")
})
