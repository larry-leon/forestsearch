# DINA and GRF routes of mr_exp_forestsearch_ci() on a binary outcome
# (dev/tasks/TASK_forestsearch_binary_exact_route_v01.md, Stage 1).
#
# No code change was needed for these routes (Stage 0, S0.3): they replay the
# native clinical stage through the same .fs_mr_pieces(), which sends binary
# outcomes to .consistency_glm_pieces(). DINA with RD is refused by the
# native search itself (.dina_assert_ratio_estimand()).

learner_binary_data <- function() {
  d <- speff2trial::ACTG175
  d <- d[d$arms %in% c(1, 3) & !is.na(d$cd420), ]
  d$treat <- as.integer(d$arms == 1)
  d$y_neg <- 1L - as.integer(d$cd420 > d$cd40)
  d$id <- seq_len(nrow(d))
  rownames(d) <- NULL
  d
}

learner_binary_args <- function(method, measure) {
  ratio <- measure %in% c("OR", "RR")
  base <- list(outcome.name = "y_neg", treat.name = "treat", id.name = "id", is.RCT = TRUE,
    confounders.name = c("age", "preanti", "wtkg", "karnof", "cd40", "cd80",
                         "hemo", "homo", "drugs", "race", "gender", "symptom"),
    conf.cont_jcuts = list(cd40 = 10, wtkg = 10), outcome_type = "binary",
    effect_measure = measure, n.min = 60, d0.min = 10, d1.min = 10, maxk = 2,
    hr.threshold = if (ratio) 1 else 0, stop_threshold = NULL, seedit = 8316951L, quiet = TRUE,
    use_lasso = FALSE, use_grf = FALSE,
    mr_inference_args = list(multiplier = "gaussian", draws = 200L, seed = 8316951L,
                             include_complement = TRUE),
    calibration = list(outer_draws = 20L, inner_draws = 20L, seed = 8316951L),
    parallel_args = list(plan = "sequential", workers = 1L, show_message = FALSE))
  extra <- switch(method,
    dina = list(subgroup_method = "dina", sg_focus = "eff", dina_select_statistic = "effect",
                dina_args = list(seed = 8316951L, n_folds = 2)),
    grf = list(subgroup_method = "grf", sg_focus = "eff", grf_selection = "frontier",
               grf_select_statistic = "effect", grf_depth = 2L, dmin.grf = 0))
  c(base, extra)
}

direct_binary_fit <- function(d, rows, measure) {
  x <- d[rows, ]
  p0 <- mean(x$y_neg[x$treat == 0]); p1 <- mean(x$y_neg[x$treat == 1])
  switch(measure, OR = stats::qlogis(p1) - stats::qlogis(p0), RR = log(p1 / p0), RD = p1 - p0)
}

test_that("DINA (OR, RR) and GRF (OR, RR, RD) routes run completely on a binary outcome", {
  skip_on_cran()
  skip_if_not_installed("speff2trial")
  skip_if_not_installed("grf")
  d <- learner_binary_data()
  cases <- list(c("dina", "OR"), c("dina", "RR"), c("grf", "OR"), c("grf", "RR"), c("grf", "RD"))
  for (cs in cases) {
    info <- paste(cs, collapse = " ")
    r <- suppressMessages(suppressWarnings(
      do.call(mr_exp_forestsearch_ci, c(list(d), learner_binary_args(cs[1], cs[2])))))
    expect_s3_class(r, "mr_exp_calibration")
    expect_identical(r$analysis$outcome_type, "binary", info = info)
    expect_identical(r$analysis$mr_inference$measure, cs[2], info = info)
    expect_identical(isTRUE(r$analysis$mr_inference$log_scale), cs[2] != "RD", info = info)
    # No replay or native-MR refusal: the zero-perturbation check passed and
    # every row, including the calibrated ones, is available.
    expect_null(r$native_mr_reason, info = info)
    expect_identical(nrow(r$intervals), 8L, info = info)
    expect_true(all(r$intervals$available), info = info)
    expect_true(length(r$members$selected) > 0L, info = info)
    un <- r$intervals[r$intervals$method == "Naive unadjusted", ]
    # Closed form of the saturated two-arm contrast; glm() reaches it to its
    # convergence tolerance (epsilon = 1e-8), hence 1e-6.
    expect_equal(un$estimate[un$target == "selected"],
                 direct_binary_fit(d, r$members$selected, cs[2]), tolerance = 1e-6, info = info)
    expect_equal(un$estimate[un$target == "complement"],
                 direct_binary_fit(d, r$members$complement, cs[2]), tolerance = 1e-6, info = info)
    set.seed(99L)
    sim <- fs_ff_simultaneous(r, matrix(stats::rnorm(nrow(d) * 20), nrow(d)))
    expect_identical(nrow(sim$intervals), 4L, info = info)
    expect_true(all(is.finite(sim$intervals$lower_95_two_sided) &
                      is.finite(sim$intervals$upper_95_two_sided)), info = info)
  }
})

test_that("DINA with RD is refused by the native search", {
  skip_on_cran()
  skip_if_not_installed("speff2trial")
  d <- learner_binary_data()
  expect_error(suppressMessages(suppressWarnings(
    do.call(mr_exp_forestsearch_ci, c(list(d), learner_binary_args("dina", "RD"))))),
    "does not support identity-scale estimands")
})
