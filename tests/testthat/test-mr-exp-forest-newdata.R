test_that("installed forest replay rule keeps the inclusive consistency floor and the first maximal row", {
  engine <- environment(mr_exp_forestsearch_ci)
  hr <- c(1.5, 1.5, 1.2, 2)
  tab <- data.frame(kk = 1:4, K = c(1, 1, 2, 2), n = c(100, 90, 80, 70), E = c(40, 35, 30, 25),
                    d1 = c(20, 18, 15, 12), m1 = NA_real_, m0 = NA_real_, HR = hr,
                    L = hr * 0.8, U = hr * 1.2)
  se <- c(0.1, 0.1, 1.0, 2.0)
  settings <- list(hr.threshold = 1, hr.threshold.consistency = 1, hr.consistency = 1,
                   gate_threshold = 1, pconsistency.threshold = 0.90, pconsistency.digits = 2L)
  P <- engine$mr_exp_exact_params(tab, log(hr), se, settings)
  select <- engine$mr_exp_exact_selector(P)
  # Rows 1 and 2 duplicate each other in the first two columns; row 3 sits at
  # rounded Pcons 0.90 exactly (column 3) and just below 0.895 (column 6).
  beta <- cbind(c(0.25, 0.25, NA, NaN), c(2, 2, 1.5, NaN),
                c(NaN, 0.1, stats::qnorm(0.95), NA), c(0.24, NA, -1, NaN),
                rep(NA_real_, 4L), c(NaN, 0.1, stats::qnorm(0.9465), NA))
  expected <- c(1L, 1L, 3L, 1L, NA_integer_, NA_integer_)
  literal <- vapply(seq_len(ncol(beta)), function(s) engine$mr_exp_exact_literal(P, beta[, s]), 1L)
  expect_identical(literal, expected)
  expect_identical(select(beta), expected)
  # The search's effect screen is strict: at zero perturbation a hazard ratio
  # equal to hr.threshold is not admitted.
  strict <- engine$mr_exp_exact_params(tab, log(hr), se, modifyList(settings,
    list(hr.threshold = 1.5, hr.threshold.consistency = 1.5)))
  expect_identical(engine$mr_exp_exact_rule(matrix(log(hr), ncol = 1L), strict), NA_integer_)
})

test_that("a new-data forest with no winner retains its cohort and unavailable intervals", {
  # Reuse the survival::gbsg fixture and its original subject IDs. A high
  # clinical floor leaves this small Cox search without a selected subgroup.
  trial <- survival::gbsg[seq_len(180L), ]
  result <- suppressMessages(mr_exp_forestsearch_ci(
    trial, outcome.name = "rfstime", event.name = "status", treat.name = "hormon",
    id.name = "pid", confounders.name = c("meno", "er"), conf_force = "er <= 0",
    subgroup_method = "consistency", sg_focus = "maxeffCons",
    consistency_method = "resample", hr.threshold = 1e4, hr.consistency = 1,
    maxk = 1L, n.min = 25L, d0.min = 3L, d1.min = 3L, stop_threshold = NULL,
    use_grf = FALSE, use_lasso = FALSE, quiet = TRUE,
    mr_inference_args = list(multiplier = "gaussian", draws = 32L, seed = 11L,
                             include_complement = TRUE),
    calibration = list(outer_draws = 20L, inner_draws = 16L, seed = 9L),
    parallel_args = list(plan = "sequential")))

  expect_s3_class(result, "mr_exp_calibration")
  expect_s3_class(result$analysis, "forestsearch")
  expect_length(result$analysis$sg.harm, 0L)
  expect_null(result$analysis$mr_inference)
  expect_identical(result$subject_id, as.character(trial$pid))
  expect_length(result$members$selected, 0L)
  expect_identical(result$members$complement, seq_len(nrow(trial)))

  rows <- result$intervals
  expect_equal(nrow(rows), 8L)
  expect_setequal(rows$target, c("selected", "complement"))
  expect_setequal(rows$method, c("Naive unadjusted", "Original normal MR-IJ",
                                "calibrated_ordinary", "calibrated_ij"))
  expect_identical(unique(rows$source), "exact replay family")
  expect_false(any(rows$available))
  expect_true(all(!is.finite(rows$lower_95_two_sided) & !is.finite(rows$upper_95_two_sided)))
  expect_true(all(!is.na(rows$reason) & nzchar(rows$reason)))
  expect_null(result$calibration$states)
  expect_error(mr_exp_forestsearch_ci(result$analysis), "[Nn]ew[ -]data")
})
