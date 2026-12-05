test_that("installed forest scan retains inclusive thresholds and the first maximal row", {
  engine <- environment(mr_exp_forestsearch_ci)
  clinical <- list(se_sub = c(0.1, 0.1, 1.0, 2.0))
  admission <- list(effect_floor = 0.25, consistency = list(c_cons = 0, p_star = 0.90))
  select <- engine$mr_exp_forest_selector(clinical, admission, digits = 2L)
  floors <- pmax(0.25, qnorm((1 + 0.895) / 2) * clinical$se_sub)
  # Rows 1 and 2 duplicate each other in the first two columns.
  beta <- cbind(c(0.25, 0.25, NA, NaN), c(2, 2, 1.5, NaN),
                c(NaN, 0.1, floors[3], NA), c(0.24, NA, -1, NaN),
                rep(NA_real_, 4L))
  native <- apply(beta, 2L, function(value) {
    eligible <- which(value >= floors)
    if (!length(eligible)) return(NA_integer_)
    eligible[which.max(value[eligible])]
  })
  expect_identical(native, c(1L, 1L, 3L, NA_integer_, NA_integer_))
  expect_identical(select(beta), native)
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
    maxk = 1L, n.min = 25L, d0.min = 3L, d1.min = 3L,
    use_grf = FALSE, use_lasso = FALSE, quiet = TRUE,
    mr_inference_args = list(multiplier = "gaussian", ci_method = "ij",
      ij_residual = "two_term", draws = 32L, seed = 11L, include_complement = TRUE),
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
  expect_false(any(rows$available))
  expect_true(all(!is.finite(rows$lower_95_two_sided) & !is.finite(rows$upper_95_two_sided)))
  expect_true(all(!is.na(rows$reason) & nzchar(rows$reason)))
  expect_null(result$calibration$states)
  expect_error(mr_exp_forestsearch_ci(result$analysis), "[Nn]ew[ -]data")
})
