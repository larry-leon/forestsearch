# One trial is generated once and its observed variables are passed to both native analyses.
learner_table1_generate <- function(k, data_stream) {
  stopifnot(length(k) == 1L, k %in% -1:1, is.integer(data_stream), length(data_stream) == 7L)
  assign(".Random.seed", data_stream, envir = .GlobalEnv)
  n_stratum <- c(20L, 40L, 80L, 260L)
  stratum <- rep(seq_along(n_stratum), n_stratum)
  x1 <- c(1L, 1L, 0L, 0L)[stratum]
  x2 <- c(1L, 0L, 1L, 0L)[stratum]
  treatment <- unlist(lapply(n_stratum, function(n) sample(rep(0:1, each = n / 2))),
                      use.names = FALSE)
  gamma <- c(8, 2 + 1.5 * sqrt(8) * max(k, 0), 3 + 1.25 * sqrt(8) * max(-k, 0), 1)[stratum]
  observed <- data.frame(id = seq_along(stratum), X1 = x1, X2 = x2, A = treatment,
                         Y = treatment * gamma + rnorm(length(stratum), sd = 10))
  list(observed = observed, gamma = gamma)
}

learner_table1_args <- function(data, learner, seeds) {
  stopifnot(learner %in% c("DINA", "GRF"))
  args <- list(df.analysis = data, subgroup_method = tolower(learner),
    treat.name = "A", outcome.name = "Y", id.name = "id", confounders.name = c("X1", "X2"),
    outcome_type = "continuous", effect_measure = "MD", adverse_outcome = TRUE, is.RCT = TRUE,
    n.min = 60L, effect.threshold = 0, sg_focus = "maxeff",
    selection_rule = "neighborhood", effect_neighborhood = .10, collapse_cuts = FALSE,
    use_twostage = FALSE, stop_threshold = NULL, pconsistency.threshold = 0, minp = 0,
    max_subgroups_search = Inf, seedit = seeds[1L], quiet = TRUE,
    parallel_args = list(plan = "sequential", workers = 1L, show_message = FALSE),
    mr_inference = TRUE,
    mr_inference_args = list(ci_method = "ij", ij_residual = "two_term", multiplier = "gaussian",
                             draws = 2000L, include_complement = TRUE, seed = seeds[2L]),
    calibration = list(outer_draws = 500L, inner_draws = 500L, seed = seeds[3L]))
  if (learner == "DINA") {
    args$dina_select_statistic <- "effect"
    args$dina_args <- list(n_folds = 2L, max_depth = 2L, seed = seeds[1L])
  } else {
    args$grf_selection <- "frontier"
    args$grf_select_statistic <- "effect"
    args$grf_depth <- 2L
    args$dmin.grf <- 0
    args$tune_grf <- FALSE
  }
  args
}

learner_table1_seeds <- function(k, replicate_id, learner) {
  stopifnot(k %in% -1:1, replicate_id >= 1L, replicate_id <= 10000L)
  index <- (as.integer(replicate_id) - 1L) * 3L + match(k, -1:1)
  1000000L + 10L * index + if (learner == "DINA") 1:3 else 4:6
}

learner_table1_score <- function(result, trial, k, replicate_id, learner) {
  method <- c("Unadjusted", "MR-IJ normal", "Calibrated IJ", "Calibrated ordinary")
  internal <- c("Naive unadjusted", "Original normal MR-IJ", "calibrated_ij", "calibrated_ordinary")
  out <- data.frame(k = k, replicate_id = replicate_id, learner = learner,
    target = rep(c("selected", "complement"), each = 4L), method = rep(method, 2L),
    selection = "none", n_selected = 0L, n_target = 0L, truth = NA_real_,
    unadjusted = NA_real_, mr = NA_real_, lower_95 = NA_real_, reason = NA_character_,
    usable_roots = NA_integer_, outer_draws = NA_integer_, observed_usable = NA_integer_,
    n_family = NA_integer_, stringsAsFactors = FALSE)
  if (inherits(result, "error")) {
    out$selection <- "error"
    out$reason <- conditionMessage(result)
    return(out)
  }
  mr <- result$analysis[["mr_inference"]]
  if (length(mr$n_family) == 1L) out$n_family <- mr$n_family
  id <- match(result$subject_id, as.character(trial$observed$id))
  stopifnot(!anyNA(id), length(id) == nrow(trial$observed), !anyDuplicated(id))
  selected <- id[result$members$selected]
  if (length(selected)) {
    stopifnot(length(selected) >= 60L,
              setequal(id[result$members$complement], setdiff(id, selected)))
    out$selection <- if (setequal(selected, which(trial$observed$X1 == 1L))) "g1" else
      if (setequal(selected, which(trial$observed$X2 == 1L))) "g2" else "other"
    out$n_selected <- length(selected)
  }
  for (target in c("selected", "complement")) {
    members <- id[result$members[[target]]]
    rows <- which(out$target == target)
    out$n_target[rows] <- length(members)
    if (length(members)) out$truth[rows] <- mean(trial$gamma[members])
    iv <- result$intervals[result$intervals$target == target, , drop = FALSE]
    ord <- match(internal, iv$method)
    stopifnot(!anyNA(ord))
    iv <- iv[ord, , drop = FALSE]
    out$unadjusted[rows] <- iv$estimate[1L]
    out$mr[rows] <- iv$estimate[2L]
    out$lower_95[rows] <- iv$lower_95
    missing <- which(!is.finite(iv$lower_95))
    if (length(missing)) {
      reason <- iv$reason[missing]
      reason[is.na(reason) | !nzchar(reason)] <- "No finite one-sided lower bound"
      out$reason[rows[missing]] <- reason
    }
    out$usable_roots[rows] <- iv$usable_roots
    out$outer_draws[rows] <- iv$outer_draws
    block <- if (target == "selected") mr else mr$complement
    if (length(block$debiased$ij_draws) == 1L) out$observed_usable[rows] <- block$debiased$ij_draws
  }
  out
}

learner_table1_trial <- function(k, replicate_id, data_stream) {
  trial <- learner_table1_generate(k, data_stream)
  rows <- lapply(c("DINA", "GRF"), function(learner) {
    args <- learner_table1_args(trial$observed, learner, learner_table1_seeds(k, replicate_id, learner))
    result <- tryCatch(do.call(mr_exp_forestsearch_ci, args), error = identity)
    learner_table1_score(result, trial, k, replicate_id, learner)
  })
  do.call(rbind, rows)
}
