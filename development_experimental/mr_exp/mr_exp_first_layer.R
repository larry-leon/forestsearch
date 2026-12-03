# First-level selected-target MR/IJ multiplier procedure.
# Experimental only: it neither changes package R/ code nor calibrates a
# second-level T**/prepivot distribution.

mr_exp_first_layer_mr_ij <- function(data, candidates, spec, selected_members,
                                     xi_star, xi_inner) {
  assemble <- utils::getFromNamespace(".fs_mr_assemble", "forestsearch")
  select <- utils::getFromNamespace(".fs_mr_select", "forestsearch")
  ij_var <- utils::getFromNamespace(".fs_mr_ij_var", "forestsearch")
  se_from_ij <- utils::getFromNamespace(".fs_mr_se_from_ij", "forestsearch")

  if (!is.data.frame(data)) data <- as.data.frame(data)
  if (!is.list(candidates) || length(candidates) != 2L ||
      is.null(names(candidates)) || anyNA(names(candidates)) ||
      any(!nzchar(names(candidates))) || anyDuplicated(names(candidates))) {
    stop("`candidates` must be a named family of exactly two fixed subgroups",
         call. = FALSE)
  }
  if (length(selected_members) == 0L || anyNA(selected_members) ||
      anyDuplicated(selected_members)) {
    stop("`selected_members` must identify one candidate without duplicate rows",
         call. = FALSE)
  }
  check_multipliers <- function(x, name, n, min_draws) {
    if (!is.matrix(x) || !is.numeric(x) || nrow(x) != n ||
        ncol(x) < min_draws || any(!is.finite(x))) {
      stop(sprintf("`%s` must be a finite numeric matrix with %d rows and at least %d columns",
                   name, n, min_draws), call. = FALSE)
    }
    storage.mode(x) <- "double"
    x
  }
  xi_star <- check_multipliers(xi_star, "xi_star", nrow(data), 1L)
  xi_inner <- check_multipliers(xi_inner, "xi_inner", nrow(data), 2L)

  fitted <- assemble(data, candidates, spec)
  if (length(fitted$names) != 2L || ncol(fitted$B) != 2L ||
      any(!is.finite(fitted$beta_hat)) || any(!is.finite(fitted$B)) ||
      any(!is.finite(fitted$sigma_D)) || any(fitted$sigma_D <= 0)) {
    stop("both fixed candidates must have finite fitted coefficients and influences",
         call. = FALSE)
  }
  labels <- as.character(fitted$names)
  selected_index <- which(vapply(candidates, function(ix) {
    setequal(as.integer(ix), as.integer(selected_members))
  }, logical(1)))
  if (length(selected_index) != 1L ||
      !identical(labels, as.character(names(candidates)))) {
    stop("`selected_members` must identify exactly one fitted candidate",
         call. = FALSE)
  }

  beta_parent <- fitted$beta_hat
  sizes <- fitted$sizes
  all_candidates <- seq_len(2L)
  choose_maxeff <- function(beta) {
    select(beta = beta, zcons = NULL, sizes = sizes,
           passers = all_candidates, rule = "maxeff", nbhd = 0.10,
           selection_rule = "neighborhood", log_scale = fitted$log_scale)
  }
  observed_winner <- choose_maxeff(beta_parent)
  if (selected_index != observed_winner) {
    stop("`selected_members` does not match observed maxeff selection",
         call. = FALSE)
  }

  # Each column is one shared-subject multiplier perturbation. The outer bank
  # creates D*. The independent inner bank is used only to recompute the two
  # MR bias terms and the IJ scale conditional on each D* state.
  delta_star <- crossprod(fitted$B, xi_star)
  delta_inner <- crossprod(fitted$B, xi_inner)
  inner_index <- seq_len(ncol(xi_inner))
  roots <- vector("list", ncol(xi_star))

  for (b in seq_len(ncol(xi_star))) {
    beta_star <- beta_parent + delta_star[, b]
    winner_star <- choose_maxeff(beta_star)
    beta_star_inner <- beta_star + delta_inner
    winner_inner <- vapply(inner_index, function(k) {
      choose_maxeff(beta_star_inner[, k])
    }, integer(1))

    # With two finite candidates and no screen, all draws have a winner. Keep
    # the usable set explicit so the two terms and IJ always share a denominator.
    selected_delta_inner <- delta_inner[cbind(winner_inner, inner_index)]
    fixed_delta_inner <- delta_inner[winner_star, inner_index]
    usable <- which(is.finite(selected_delta_inner) & is.finite(fixed_delta_inner))
    if (length(usable) < 2L) {
      roots[[b]] <- data.frame(
        draw = b, status = "unusable", selected_index = winner_star,
        selected_label = labels[[winner_star]],
        reference_working = beta_parent[[winner_star]],
        unadjusted_working = beta_star[[winner_star]],
        selection_bias = NA_real_, fixed_bias = NA_real_,
        mr_estimate_working = NA_real_, ij_raw_variance = NA_real_,
        ij_corrected_variance = NA_real_, ij_variance_used = NA_real_,
        ij_se = NA_real_, ij_source = NA_character_, T_star = NA_real_,
        n_inner_usable = length(usable), stringsAsFactors = FALSE)
      next
    }

    selection_bias <- mean(selected_delta_inner[usable])
    fixed_bias <- mean(fixed_delta_inner[usable])
    mr_estimate <- beta_star[[winner_star]] - selection_bias - fixed_bias
    residual <- rep(NA_real_, ncol(xi_inner))
    residual[usable] <- (selection_bias + fixed_bias) -
      selected_delta_inner[usable] - fixed_delta_inner[usable]
    ij <- ij_var(xi_inner, residual, usable)
    ij_se <- se_from_ij(ij, fitted$sigma_D[[winner_star]])

    # Immediate-parent centering: the child-selected identity's unadjusted
    # coefficient from D, not D*'s MR estimate and not the original winner's
    # coefficient when selection changes.
    reference <- beta_parent[[winner_star]]
    roots[[b]] <- data.frame(
      draw = b, status = "ok", selected_index = winner_star,
      selected_label = labels[[winner_star]],
      reference_working = reference,
      unadjusted_working = beta_star[[winner_star]],
      selection_bias = selection_bias, fixed_bias = fixed_bias,
      mr_estimate_working = mr_estimate,
      ij_raw_variance = ij$tilde_V,
      ij_corrected_variance = ij$hat_V,
      ij_variance_used = ij_se$var, ij_se = ij_se$se,
      ij_source = ij_se$source,
      T_star = (mr_estimate - reference) / ij_se$se,
      n_inner_usable = ij$B_ok, stringsAsFactors = FALSE)
  }

  draws <- do.call(rbind, roots)
  rownames(draws) <- NULL
  usable <- which(draws$status == "ok" & is.finite(draws$T_star))
  list(
    status = if (length(usable)) "ok" else "unusable",
    selected_parent_index = observed_winner,
    selected_parent_label = labels[[observed_winner]],
    beta_parent = stats::setNames(beta_parent, labels),
    log_scale = fitted$log_scale,
    covariance = crossprod(fitted$B),
    ordinary_se = stats::setNames(fitted$sigma_D, labels),
    draws = draws,
    summary = list(
      n_outer = ncol(xi_star), n_outer_usable = length(usable),
      n_inner = ncol(xi_inner),
      reselection_rate = if (length(usable))
        mean(draws$selected_index[usable] != observed_winner) else NA_real_,
      ij_sources = table(factor(draws$ij_source[usable],
                                levels = c("ij", "ij_raw", "wald_fallback"))),
      outer_bank = "xi_star", conditional_mr_ij_bank = "xi_inner",
      selection = "fixed two-candidate maxeff; no screening",
      centering = "parent unadjusted coefficient for child-selected identity",
      studentization = "original two-term MR IJ scale with existing fallback",
      distributional_calibration = "not performed")
  )
}
