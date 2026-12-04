# Clinical coefficient block for learned identifiers. Observed ranking uses the
# native per-candidate fit with the six-member minimum used by both wrappers.
# Keep every candidate's position even when its reporting fit is unavailable.
mr_exp_learner_fit <- function(data, candidates, spec, subject_id) {
  n <- nrow(data)
  keys <- names(candidates)
  subject_id <- as.character(subject_id)
  stopifnot(is.data.frame(data), length(subject_id) == n, !anyNA(subject_id),
            all(nzchar(subject_id)), !anyDuplicated(subject_id),
            is.list(candidates), length(candidates) > 0L, !is.null(keys),
            !anyNA(keys), all(nzchar(keys)), !anyDuplicated(keys))
  model_cols <- c(spec$treat.name, spec$outcome.name, spec$event.name,
                  spec$offset.name, spec$adjust_covariates)
  stopifnot(all(model_cols %in% names(data)),
            all(complete.cases(data[, model_cols, drop = FALSE])))
  valid_members <- function(ix) {
    is.numeric(ix) && !anyNA(ix) && !anyDuplicated(ix) &&
      all(ix >= 1L & ix <= n & ix == floor(ix))
  }
  stopifnot(all(vapply(candidates, valid_members, logical(1))))
  complements <- lapply(candidates, function(ix) setdiff(seq_len(n), ix))
  members <- c(unname(candidates), unname(complements))
  pieces <- getFromNamespace(".fs_mr_pieces", "forestsearch")
  beta <- rank_beta <- se <- rep(NA_real_, length(members))
  psi <- matrix(NA_real_, n, length(members),
                dimnames = list(subject_id, c(keys, paste0(keys, "^c"))))
  log_scale <- identical(spec$outcome_type, "survival") ||
    spec$effect_measure %in% c("HR", "OR", "RR", "IRR")
  for (j in seq_along(members)) {
    ix <- members[[j]]
    if (length(ix) < 6L) next
    pc <- tryCatch(pieces(data[ix, , drop = FALSE], spec), error = function(e) NULL)
    if (is.null(pc) || !is.finite(pc$beta_hat)) next
    rank_beta[j] <- pc$beta_hat
    log_scale <- isTRUE(pc$log_scale)
    if (length(pc$dfbeta) != length(ix) || any(!is.finite(pc$dfbeta)) ||
        !is.finite(pc$sigma_D) || pc$sigma_D <= 0) next
    psi[, j] <- 0
    psi[ix, j] <- pc$dfbeta
    beta[j] <- pc$beta_hat
    se[j] <- sqrt(sum(pc$dfbeta^2))
  }
  g <- seq_along(candidates)
  comp <- length(g) + g
  list(rank_beta = rank_beta[g], beta_sub = beta[g], beta_comp = beta[comp],
       se_sub = se[g], se_comp = se[comp], Psi = psi, covariance = crossprod(psi),
       log_scale = log_scale, labels = keys, subject_id = subject_id,
       candidates = candidates, complement_members = complements)
}

# Run a collected observed-data analysis only when the collector supplies
# subject-level discovery derivatives. Synthetic engine fixtures invoke the
# lower-level mr_exp_forest_layers() explicitly.
mr_exp_learner_replay <- function(collected, observed_bank, star, inner, keep_winners = FALSE) {
  if (is.null(collected$discovery$Psi)) {
    stop("Discovery contributions unavailable: ", collected$contribution_status, call. = FALSE)
  }
  fit <- collected$fit
  if (!identical(names(collected$discovery$value), fit$labels)) {
    stop("Learner discovery scores must follow the clinical candidate order", call. = FALSE)
  }
  if (any(is.finite(fit$rank_beta) & !is.finite(fit$beta_sub))) {
    stop("Clinical ranking coefficient lacks subject-aligned contributions", call. = FALSE)
  }
  result <- mr_exp_forest_layers(fit, collected$selector, observed_bank, star, inner,
                                 discovery = collected$discovery, keep_winners = keep_winners)
  if (!identical(as.integer(result$winner), as.integer(collected$winner))) {
    stop("Replay and collector disagree on the observed selection", call. = FALSE)
  }
  result$availability <- mr_exp_learner_availability(result, fit)
  result$contribution_status <- collected$contribution_status
  result
}

# One row per reported method and target. A finite observed MR estimate can
# coexist with zero finite calibration roots or missing simultaneous bounds.
# The root count applies only to methods using a selected-target calibration
# distribution. An observation with no winner has an empty availability table.
mr_exp_learner_availability <- function(result, fit) {
  limits <- result$intervals
  availability <- data.frame(target = as.character(limits$target),
                             method = as.character(limits$method))
  for (field in c("lower_95", "upper_95", "lower_95_two_sided", "upper_95_two_sided")) {
    availability[[field]] <- is.finite(limits[[field]])
  }
  availability$usable_roots <- rep(NA_integer_, nrow(availability))
  availability$outer_draws <- rep(NROW(result$states), nrow(availability))
  if (!nrow(availability)) return(availability)
  ij <- list(selected = result$states$T_sub, complement = result$states$T_comp)
  ordinary <- mr_exp_ordinary_roots(fit, result$states)
  counts <- function(x) sum(is.finite(x))
  for (target in names(ij)) {
    same <- availability$target == target
    availability$usable_roots[same & availability$method == "Nested MR calibrated IJ"] <- counts(ij[[target]])
    availability$usable_roots[same & availability$method == "Ordinary robust-SE MR"] <- counts(ordinary[[target]])
  }
  availability
}
