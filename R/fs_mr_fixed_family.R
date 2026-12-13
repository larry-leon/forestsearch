# Fixed-family multiplier-resampling (MR) inference: F1-F7.
#
# Independent exported functions for a prespecified family of candidate
# subgroups. They implement the v15 manuscript definitions (sections 2 and 4,
# supplement S5) under decisions D1-D7 of
# dev/tasks/REQUIREMENTS_fs_mr_branch_2026-12-07_v03.md. Nothing here changes
# an existing function: the private calibration engine shipped in
# inst/mr-exp/ is reached unchanged through the environment of the exported
# mr_exp_forestsearch_ci() closure, exactly as the package already does.
#
# All banks are supplied by the caller as n x B matrices of standard normal
# subject multipliers (Gaussian multipliers, D3), rows in data order.
# Estimates, scales and bounds are on the working coefficient scale (log for
# ratio measures; see the fit's log_scale flag).

# The private two-level engine, unchanged.
.fs_ff_engine <- function() environment(mr_exp_forestsearch_ci)

.fs_ff_bank <- function(x, name, n, minimum) {
  .fs_ff_engine()$mr_exp_mr_calibration_validate_bank(x, name, n, minimum)
}

.fs_ff_check_fit <- function(fit) {
  need <- c("beta_sub", "beta_comp", "se_sub", "se_comp", "Psi")
  if (!is.list(fit) || !all(need %in% names(fit)))
    stop("`fit` must contain beta_sub, beta_comp, se_sub, se_comp and Psi ",
         "(see fs_ff_fit())", call. = FALSE)
  G <- length(fit$beta_sub)
  if (G < 1L || length(fit$beta_comp) != G || length(fit$se_sub) != G ||
      length(fit$se_comp) != G || !is.matrix(fit$Psi) || ncol(fit$Psi) != 2L * G)
    stop("`fit` has inconsistent dimensions: Psi must be n x 2G", call. = FALSE)
  invisible(G)
}

.fs_ff_rows <- function(target, method, estimate, scale, lower, upper,
                        lower2, upper2, critical = NA_real_) {
  data.frame(target = target, method = method, estimate = unname(estimate),
             scale = unname(scale), lower_95 = unname(lower), upper_95 = unname(upper),
             lower_95_two_sided = unname(lower2), upper_95_two_sided = unname(upper2),
             critical_value = unname(critical), stringsAsFactors = FALSE)
}

# ---------------------------------------------------------------------------
# F1. Prespecified-family fitter
# ---------------------------------------------------------------------------

#' Fit a prespecified family of subgroups and their complements
#'
#' Fits the working treatment-effect model in each named candidate subgroup
#' and, optionally, in its induced complement, through forestsearch's native
#' Cox and GLM routes (`.fs_mr_assemble()`). The subject-aligned influence
#' matrix uses native Cox DFBETA for survival outcomes and the HC3 one-step
#' GLM contribution for binary, continuous and count outcomes, with no
#' design-cell centering. This is the fixed-family counterpart of the
#' candidate fits made during a forest search (v15 eqs. 4.1-4.2).
#'
#' A coordinate is unavailable (`NA` coefficient, standard error and influence
#' column) when the fit lacks a treatment arm, fails the native existence
#' check (at least one event per arm for HR, OR/RR cell rules, at least one
#' positive count per arm for IRR), fails to converge, or has a non-positive or
#' non-finite scale or non-finite contributions. With
#' `include_complement = FALSE` every complement coordinate is unavailable,
#' which is the subgroup-only family of the two-candidate benchmark.
#'
#' The returned list can be passed as the `fit` argument of [fs_ff_observed()],
#' [fs_ff_calibrate()], [fs_ff_simultaneous()], [fs_ff_unadjusted()] and
#' [fs_ff_gh()].
#'
#' @param data Analysis data frame, one row per subject.
#' @param candidates Named list of integer row-index vectors into `data`, one
#'   per prespecified subgroup, in family order.
#' @param spec List with `outcome_type` (`"survival"`, `"binary"`,
#'   `"continuous"` or `"count"`), `effect_measure` (`"HR"`, `"OR"`, `"RR"`,
#'   `"RD"`, `"MD"` or `"IRR"`), `treat.name` (0/1 treatment), `outcome.name`,
#'   `event.name` (survival), and optionally `offset.name`,
#'   `adjust_covariates` and `adverse_outcome`.
#' @param include_complement Logical; fit the induced complements (default
#'   `TRUE`).
#' @param subject_id Unique subject identifiers aligned with the rows of
#'   `data`.
#' @return A list of class `fs_ff_fit` with `beta_sub`, `beta_comp`,
#'   `se_sub`, `se_comp` (length G), `Psi` (n x 2G; subgroup columns then
#'   complement columns, zero outside each fit), `covariance` (`crossprod(Psi)`),
#'   `labels`, `candidates`, `complement_members`, `log_scale`, `existence`
#'   (reason per coordinate, `""` when the existence check passed),
#'   `missing_screen_fit`, `subject_id` and `include_complement`.
#' @seealso [fs_ff_selector_max()], [fs_ff_observed()]
#' @export
fs_ff_fit <- function(data, candidates, spec, include_complement = TRUE,
                      subject_id = rownames(data)) {
  stopifnot(is.data.frame(data), is.list(candidates), length(candidates) > 0L,
    !is.null(names(candidates)), all(nzchar(names(candidates))),
    !anyDuplicated(names(candidates)),
    all(vapply(candidates, function(i) is.numeric(i) && length(i) > 0 && !anyNA(i) &&
      !anyDuplicated(i) && all(i == as.integer(i) & i >= 1L & i <= nrow(data)), logical(1))),
    is.logical(include_complement), length(include_complement) == 1L,
    !is.na(include_complement))
  cols <- c(spec$treat.name, spec$outcome.name, spec$event.name,
            spec$adjust_covariates, spec$offset.name)
  stopifnot(all(cols %in% names(data)), all(stats::complete.cases(data[, cols, drop = FALSE])))
  subject_id <- as.character(subject_id)
  stopifnot(length(subject_id) == nrow(data), !anyNA(subject_id),
            all(nzchar(subject_id)), !anyDuplicated(subject_id))
  if (!spec$outcome_type %in% c("survival", "binary", "continuous", "count"))
    stop("Unsupported outcome_type: ", spec$outcome_type, call. = FALSE)
  if (is.null(spec$effect_measure))
    spec$effect_measure <- switch(spec$outcome_type, survival = "HR",
                                  binary = "OR", continuous = "MD", count = "IRR")
  G <- length(candidates)
  all_ids <- seq_len(nrow(data))
  comps <- lapply(candidates, function(i) setdiff(all_ids, i))
  members <- c(unname(candidates), unname(comps))
  # Opaque labels prevent collisions with user-provided subgroup names.
  names(members) <- paste0("coordinate", seq_along(members))
  treatment <- data[[spec$treat.name]]
  if (!all(treatment %in% 0:1)) stop("Treatment must be coded 0/1", call. = FALSE)
  fitted <- c(rep(TRUE, G), rep(include_complement, G))
  existence <- vapply(seq_along(members), function(k) {
    if (!fitted[k]) return("complement not requested")
    ix <- members[[k]]
    if (length(unique(treatment[ix])) < 2L) return("missing treatment arm")
    if (spec$outcome_type == "continuous") return("")
    if (spec$outcome_type == "count") {
      y <- data[[spec$outcome.name]][ix]
      cells <- c(e0 = sum(treatment[ix] == 0L & y > 0), ne0 = NA_integer_,
                 e1 = sum(treatment[ix] == 1L & y > 0), ne1 = NA_integer_)
    } else {
      y <- if (spec$outcome_type == "survival") data[[spec$event.name]] else
        data[[spec$outcome.name]]
      # The native binary estimator checks existence on the adverse scale,
      # after flipping Y when adverse_outcome = FALSE
      # (R/glm_effect_estimators.R:408-427).
      if (spec$outcome_type == "binary" && isFALSE(spec$adverse_outcome)) y <- 1L - y
      cells <- .fs_binary_cells(y[ix], treatment[ix])
    }
    reason <- .fs_existence_reason(spec$effect_measure, cells)
    if (is.null(reason)) "" else reason
  }, "")
  names(existence) <- names(members)
  # A failed existence check removes that fit from the working family.
  estimable <- which(existence == "")
  asm <- .fs_mr_assemble(data, members[estimable], spec)
  beta <- se <- rep(NA_real_, 2L * G)
  Psi <- matrix(NA_real_, nrow(data), 2L * G)
  valid <- is.finite(asm$beta_hat) & is.finite(asm$sigma_D) & asm$sigma_D > 0 &
           colSums(!is.finite(asm$B)) == 0
  id <- estimable[which(asm$keep)[valid]]
  beta[id] <- asm$beta_hat[valid]
  se[id] <- asm$sigma_D[valid]
  Psi[, id] <- asm$B[, valid, drop = FALSE]
  s <- seq_len(G)
  comp <- G + s
  colnames(Psi) <- c(names(candidates), paste0(names(candidates), "^c"))
  structure(list(beta_sub = beta[s], beta_comp = beta[comp], se_sub = se[s],
    se_comp = se[comp], Psi = Psi, covariance = crossprod(Psi),
    labels = names(candidates), candidates = candidates,
    complement_members = comps, log_scale = asm$log_scale, existence = existence,
    missing_screen_fit = which(existence[s] == "" & !is.finite(beta[s])),
    subject_id = subject_id, include_complement = include_complement),
    class = c("fs_ff_fit", "list"))
}

# ---------------------------------------------------------------------------
# F2. Fixed-family selection maps
# ---------------------------------------------------------------------------

#' Selection maps for a fixed candidate family
#'
#' Each function returns a selector: a function of a G x B matrix of
#' subgroup coefficient states (one column per observed or perturbed state)
#' that returns one candidate index, or `NA` when nothing is selected, per
#' column. Selectors are the `select` argument of [fs_ff_observed()] and
#' [fs_ff_calibrate()].
#'
#' `fs_ff_selector_max()` is the unscreened maximal-effect map (v15 2.1):
#' the largest finite coefficient, first index on ties; `NA` when no
#' coefficient is finite.
#'
#' `fs_ff_selector_threshold()` is the fixed-threshold screen (v15 section 3):
#' candidate g is admitted when \eqn{b_g \ge t_g}, with
#' \eqn{t_g = \max\{c_{screen}, c_{cons} + z_{(1+p^\star)/2} s_g\}}.
#' The comparison is inclusive and the probability is not rounded (D6). The
#' scales `se` are held at their fitted values at every perturbation. Among
#' admitted candidates the largest coefficient is selected, first index on
#' ties; `NA` when none is admitted. A candidate with a non-finite threshold
#' or coefficient is never admitted.
#'
#' @param se Fitted ordinary standard errors of the G subgroup coefficients
#'   (for example `fit$se_sub` from [fs_ff_fit()]).
#' @param c_screen Effect screen \eqn{c_{screen}}; `-Inf` disables it.
#' @param c_cons Consistency threshold \eqn{c_{cons}}.
#' @param p_star Consistency probability \eqn{p^\star \in (0, 1)}.
#' @return A function `function(b)` returning an integer vector with one
#'   element per column of `b`. The threshold selector carries the thresholds
#'   \eqn{t_g} as attribute `"threshold"`.
#' @examples
#' sel <- fs_ff_selector_threshold(se = c(1, 2), c_screen = 0, c_cons = 0,
#'                                 p_star = 0.90)
#' sel(cbind(c(2, 1), c(0, 0)))
#' fs_ff_selector_max()(cbind(c(1, 3), c(2, 2)))
#' @export
fs_ff_selector_max <- function() {
  function(b) {
    b <- as.matrix(b)
    ok <- is.finite(b)
    b[!ok] <- -Inf
    h <- max.col(t(b), ties.method = "first")
    h[colSums(ok) == 0L] <- NA_integer_
    h
  }
}

#' @rdname fs_ff_selector_max
#' @export
fs_ff_selector_threshold <- function(se, c_screen, c_cons, p_star) {
  stopifnot(is.numeric(se), length(se) > 0L, is.numeric(c_screen),
            length(c_screen) == 1L, !is.na(c_screen), is.numeric(c_cons),
            length(c_cons) == 1L, is.finite(c_cons), is.numeric(p_star),
            length(p_star) == 1L, is.finite(p_star), p_star > 0, p_star < 1)
  threshold <- pmax(c_screen, c_cons + stats::qnorm((1 + p_star) / 2) * se)
  G <- length(threshold)
  selector <- function(b) {
    b <- as.matrix(b)
    if (nrow(b) != G) stop("Selector expects ", G, " rows", call. = FALSE)
    ok <- is.finite(b) & is.finite(threshold) & b >= threshold
    b[!ok] <- -Inf
    h <- max.col(t(b), ties.method = "first")
    h[colSums(ok) == 0L] <- NA_integer_
    h
  }
  environment(selector) <- list2env(list(threshold = threshold, G = G),
                                    parent = baseenv())
  structure(selector, threshold = threshold)
}

# ---------------------------------------------------------------------------
# F6. Unadjusted bounds
# ---------------------------------------------------------------------------

#' Unadjusted Wald bounds for the selected subgroup and its complement
#'
#' One-sided nominal 95% bounds \eqn{\hat\beta \mp z_{0.95} s} and the
#' two-sided interval \eqn{\hat\beta \pm z_{0.975} s}, where \eqn{s} is the
#' fitted ordinary (robust) standard error of the selected coordinate
#' (v15 line 299).
#'
#' @param fit Output of [fs_ff_fit()] (or any list with `beta_sub`,
#'   `beta_comp`, `se_sub`, `se_comp`, `Psi`).
#' @param selected Index of the selected subgroup in the family.
#' @return Data frame with one `"Unadjusted"` row per target (`"selected"`,
#'   `"complement"`): `estimate`, `scale`, `lower_95`, `upper_95`,
#'   `lower_95_two_sided`, `upper_95_two_sided`, `critical_value`.
#' @export
fs_ff_unadjusted <- function(fit, selected) {
  G <- .fs_ff_check_fit(fit)
  stopifnot(length(selected) == 1L, !is.na(selected), selected %in% seq_len(G))
  z1 <- stats::qnorm(0.95)
  z2 <- stats::qnorm(0.975)
  est <- c(fit$beta_sub[[selected]], fit$beta_comp[[selected]])
  s <- c(fit$se_sub[[selected]], fit$se_comp[[selected]])
  .fs_ff_rows(c("selected", "complement"), "Unadjusted", est, s,
              est - z1 * s, est + z1 * s, est - z2 * s, est + z2 * s, z1)
}

# ---------------------------------------------------------------------------
# F3. Observed MR and MR-IJ normal bounds
# ---------------------------------------------------------------------------

#' Observed two-term MR adjustment and MR-IJ normal bounds for a fixed family
#'
#' Selects \eqn{\hat H} with `select` at the fitted subgroup coefficients,
#' recomputes the selection at \eqn{\hat\beta + \Psi^\top\xi_b} for every
#' column \eqn{\xi_b} of the supplied observed bank, and returns, separately
#' for the selected subgroup and its complement, the two-term adjustment
#' \eqn{b}, the adjusted estimate \eqn{\tilde\beta = \hat\beta - b}, the
#' finite-bank IJ scale and the MR-IJ normal bounds (v15 eq. 4.4 and S5).
#' Each target keeps its own retained draws (a selected child with finite
#' increments for both its coordinate and the fixed observed coordinate).
#' One retained draw suffices for the means. The IJ scale uses the
#' Monte Carlo-corrected value if positive, otherwise the uncorrected value,
#' otherwise the ordinary scale. With zero retained draws the subgroup MR
#' estimate is unavailable and a fitted complement keeps its unadjusted
#' estimate.
#'
#' The calculation reuses the package's private two-level engine with a zero
#' parent, unchanged.
#'
#' @param fit Output of [fs_ff_fit()].
#' @param select A selector, e.g. from [fs_ff_selector_max()] or
#'   [fs_ff_selector_threshold()].
#' @param observed_bank n x M matrix of standard normal subject multipliers
#'   (M >= 2), rows aligned with the fit.
#' @return A list of class `fs_ff_observed` with `selected_index`,
#'   `selected_label`, `estimates` (one row per target: `estimate`, `mr`,
#'   `bias`, `bias_selection`, `bias_fixed`, `ordinary_se`, `ij_se`,
#'   `ij_source`, `n_retained`), `intervals` (`"Unadjusted"` and
#'   `"MR-IJ normal"` rows, see [fs_ff_unadjusted()]), `log_scale` and the
#'   engine's raw observed `state`. With no observed selection,
#'   `selected_index` is `NA` and `estimates`/`intervals` are `NULL`.
#' @export
fs_ff_observed <- function(fit, select, observed_bank) {
  G <- .fs_ff_check_fit(fit)
  stopifnot(is.function(select))
  E <- .fs_ff_engine()
  observed_bank <- .fs_ff_bank(observed_bank, "observed_bank", nrow(fit$Psi), 2L)
  h <- E$mr_exp_replay_select(select, matrix(fit$beta_sub, ncol = 1L), G)
  out <- list(selected_index = h, selected_label = NA_character_,
              estimates = NULL, intervals = NULL, log_scale = fit$log_scale,
              state = NULL)
  if (is.na(h)) return(structure(out, class = "fs_ff_observed"))
  state <- E$mr_exp_observed_replay_state(fit, select, h, observed_bank)
  est <- c(fit$beta_sub[[h]], fit$beta_comp[[h]])
  ord <- c(fit$se_sub[[h]], fit$se_comp[[h]])
  pick <- function(field) vapply(c("sub", "comp"), function(x)
    as.numeric(state[[sub("%", x, field, fixed = TRUE)]]), numeric(1), USE.NAMES = FALSE)
  mr <- pick("mr_%")
  ij <- pick("ij_%_se")
  bsel <- pick("bias_%_selection")
  bfix <- pick("bias_%_fixed")
  estimates <- data.frame(target = c("selected", "complement"), estimate = est,
    mr = mr, bias = bsel + bfix, bias_selection = bsel, bias_fixed = bfix,
    ordinary_se = ord, ij_se = ij,
    ij_source = c(as.character(state$ij_sub_source), as.character(state$ij_comp_source)),
    n_retained = c(state$n_inner_sub, state$n_inner_comp), stringsAsFactors = FALSE)
  z1 <- stats::qnorm(0.95)
  z2 <- stats::qnorm(0.975)
  normal <- .fs_ff_rows(c("selected", "complement"), "MR-IJ normal", mr, ij,
                        mr - z1 * ij, mr + z1 * ij, mr - z2 * ij, mr + z2 * ij, z1)
  out$selected_label <- if (!is.null(fit$labels)) fit$labels[[h]] else NA_character_
  out$estimates <- estimates
  out$intervals <- rbind(fs_ff_unadjusted(fit, h), normal)
  out$state <- state
  structure(out, class = "fs_ff_observed")
}

# ---------------------------------------------------------------------------
# F4. Two-level calibration
# ---------------------------------------------------------------------------

#' Two-level calibrated MR-IJ and MR-SE bounds for a fixed family
#'
#' For each first-level perturbation \eqn{\hat\theta^* = \hat\theta + \Psi^\top
#' \xi^*} (columns of `star`) with a selected child \eqn{\hat H^*}, repeats the
#' observed two-term MR calculation with the shared inner bank, forms the
#' numerator \eqn{e^* = D^*_{\hat H^*} - b^*} centered at the observed
#' coefficient of the child-selected identity, and studentizes it by the
#' child's finite-bank IJ scale (MR-IJ calibrated) or its fitted ordinary
#' scale (MR-SE calibrated). Signed type-1 quantiles of the finite roots give
#' the one-sided bounds \eqn{L_1 = \tilde\beta - s q_{0.95}},
#' \eqn{U_1 = \tilde\beta - s q_{0.05}} and the two-sided interval
#' \eqn{[\tilde\beta - s q_{0.975}, \tilde\beta - s q_{0.025}]}
#' (v15 eqs. 4.5-4.7), separately for the selected subgroup and its
#' complement. Each first-level state requires at least two retained inner
#' draws per target.
#'
#' The computation is the package's private two-level engine
#' (`mr_exp_calibration_bank()` and its ordinary-scale companions), called
#' unchanged.
#'
#' @param fit Output of [fs_ff_fit()].
#' @param select The selector used for `observed`.
#' @param star n x B first-level bank of standard normal multipliers (B >= 20).
#' @param inner n x M shared inner bank (M >= 2), independent of `star`.
#' @param observed Output of [fs_ff_observed()] for the same fit and selector:
#'   supplies \eqn{\hat H}, \eqn{\tilde\beta} and the IJ scale \eqn{s}.
#' @param parallel_args Optional `list(plan, workers)` passed to the engine;
#'   `NULL` (default) computes sequentially.
#' @return A list of class `fs_ff_calibration` with `intervals`
#'   (`"MR-IJ calibrated"` and `"MR-SE calibrated"` rows per target),
#'   `quantiles` (`ij` and `ordinary`, each per target at 0.95, 0.05, 0.975,
#'   0.025), `counts` (per target: first-level draws, parents with a winner,
#'   finite IJ and ordinary roots, retained inner draws) and the engine's
#'   per-parent `states`.
#' @export
fs_ff_calibrate <- function(fit, select, star, inner, observed, parallel_args = NULL) {
  G <- .fs_ff_check_fit(fit)
  stopifnot(is.function(select), inherits(observed, "fs_ff_observed") ||
              all(c("selected_index", "estimates") %in% names(observed)))
  h <- observed$selected_index
  if (length(h) != 1L || is.na(h)) stop("`observed` has no selected subgroup", call. = FALSE)
  E <- .fs_ff_engine()
  n <- nrow(fit$Psi)
  star <- .fs_ff_bank(star, "star", n, 20L)
  inner <- .fs_ff_bank(inner, "inner", n, 2L)
  states <- E$mr_exp_calibration_bank(fit, star, inner, select = select,
                                      parallel_args = parallel_args)
  probs <- c(.95, .05, .975, .025)
  qi <- lapply(list(selected = states$T_sub, complement = states$T_comp), function(x)
    stats::setNames(vapply(probs, function(p) E$mr_exp_mr_calibration_quantile(x, p),
                           numeric(1)), as.character(probs)))
  qo <- E$mr_exp_ordinary_quantiles(fit, states, probs)
  est <- observed$estimates
  mr <- est$mr[match(c("selected", "complement"), est$target)]
  ij <- est$ij_se[match(c("selected", "complement"), est$target)]
  rows_ij <- do.call(rbind, lapply(1:2, function(i) {
    q <- qi[[i]]
    .fs_ff_rows(names(qi)[i], "MR-IJ calibrated", mr[i], ij[i],
                mr[i] - ij[i] * q[["0.95"]], mr[i] - ij[i] * q[["0.05"]],
                mr[i] - ij[i] * q[["0.975"]], mr[i] - ij[i] * q[["0.025"]], q[["0.95"]])
  }))
  ord <- E$mr_exp_ordinary_limits(fit, h, mr, qo)
  scales <- sqrt(colSums(fit$Psi^2))[h + c(0L, G)]
  rows_ord <- .fs_ff_rows(ord$target, "MR-SE calibrated", mr, scales,
    ord$lower_95, ord$upper_95, ord$lower_95_two_sided, ord$upper_95_two_sided,
    c(qo$selected[["0.95"]], qo$complement[["0.95"]]))
  roots <- E$mr_exp_ordinary_roots(fit, states)
  counts <- data.frame(target = c("selected", "complement"),
    first_level_draws = ncol(star), inner_draws = ncol(inner),
    parents_with_winner = sum(!is.na(states$selected_index)),
    usable_roots_ij = c(sum(is.finite(states$T_sub)), sum(is.finite(states$T_comp))),
    usable_roots_ordinary = c(sum(is.finite(roots$selected)), sum(is.finite(roots$complement))),
    retained_inner_draws = c(sum(states$n_inner_sub, na.rm = TRUE),
                             sum(states$n_inner_comp, na.rm = TRUE)),
    stringsAsFactors = FALSE)
  structure(list(intervals = rbind(rows_ij, rows_ord),
                 quantiles = list(ij = qi, ordinary = qo), counts = counts,
                 states = states), class = "fs_ff_calibration")
}

# ---------------------------------------------------------------------------
# F5. Per-family simultaneous and MR-simultaneous
# ---------------------------------------------------------------------------

#' Per-family simultaneous and MR-simultaneous bounds
#'
#' The subgroup coordinates and the complement coordinates form separate
#' families (D2). For one family let \eqn{Z_{jb}} be the first-level increment
#' \eqn{(\Psi^\top\xi_b)_j} divided by the coordinate's ordinary standard
#' error \eqn{\|\Psi_{\cdot j}\|_2}. The critical values are
#' \eqn{c_L = q_{0.95}(\max_j Z_{jb})}, \eqn{c_U = -q_{0.05}(\min_j Z_{jb})}
#' and \eqn{c_2 = q_{0.95}(\max_j |Z_{jb}|)} (type-1 quantiles). With center
#' \eqn{\mu} and the selected coordinate's ordinary standard error \eqn{s}, the
#' bounds are \eqn{L_1 = \mu - s c_L}, \eqn{U_1 = \mu + s c_U} and
#' \eqn{[\mu - s c_2, \mu + s c_2]}. Simultaneous bounds center at
#' \eqn{\hat\beta}; MR-simultaneous bounds center at \eqn{\tilde\beta}
#' (v15 S5, lines 1910-1927). If any coordinate of a family has a
#' non-finite or non-positive scale, that family's critical values are
#' unavailable; the other family is evaluated separately.
#'
#' @param x Either the output of [fs_ff_fit()], or a result of
#'   [mr_exp_forestsearch_ci()] whose calibration ran (its calibration fit and
#'   winner, and the native MR estimates of its `"Original normal MR-IJ"`
#'   rows, are used). This is the route for analyses through the installed
#'   interface, which returns no simultaneous rows.
#' @param star n x B first-level bank of standard normal multipliers (B >= 20),
#'   rows aligned with the fit (for an `mr_exp_forestsearch_ci()` result, in
#'   the order of its `subject_id`).
#' @param observed For a fit `x`: output of [fs_ff_observed()], supplying the
#'   selected index and MR centers. Ignored for an `mr_exp_forestsearch_ci()`
#'   result.
#' @param selected For a fit `x` without `observed`: the selected index. Only
#'   the Simultaneous rows are then available.
#' @return A list of class `fs_ff_simultaneous` with `critical` (one row per
#'   family: `c_L`, `c_U`, `c_2`, `available`), `intervals` (`"Simultaneous"`
#'   and `"MR-simultaneous"` rows per target) and `selected_index`.
#' @export
fs_ff_simultaneous <- function(x, star, observed = NULL, selected = NULL) {
  mr <- c(NA_real_, NA_real_)
  if (inherits(x, "mr_exp_calibration")) {
    cal <- x$calibration
    if (is.null(cal$fit) || is.null(cal$winner) || is.na(cal$winner))
      stop("The mr_exp_forestsearch_ci() result has no calibration fit or winner",
           call. = FALSE)
    fit <- cal$fit
    selected <- cal$winner
    # The native two-term MR estimate on the working scale; the calibration
    # verifies it against its observed-bank replay when one is available.
    iv <- x$intervals
    if (!is.null(iv)) {
      row <- function(tg) which(iv$target == tg & iv$method == "Original normal MR-IJ")
      mr <- vapply(c("selected", "complement"), function(tg)
        if (length(row(tg)) == 1L) as.numeric(iv$estimate[row(tg)]) else NA_real_,
        numeric(1), USE.NAMES = FALSE)
    }
  } else {
    fit <- x
    if (!is.null(observed)) {
      selected <- observed$selected_index
      est <- observed$estimates
      if (!is.null(est)) mr <- est$mr[match(c("selected", "complement"), est$target)]
    }
  }
  G <- .fs_ff_check_fit(fit)
  stopifnot(length(selected) == 1L, !is.na(selected), selected %in% seq_len(G))
  star <- .fs_ff_bank(star, "star", nrow(fit$Psi), 20L)
  q <- function(v, p) .fs_ff_engine()$mr_exp_mr_calibration_quantile(v, p)
  family <- list(subgroup = seq_len(G), complement = G + seq_len(G))
  critical <- do.call(rbind, lapply(names(family), function(f) {
    psi <- fit$Psi[, family[[f]], drop = FALSE]
    se <- sqrt(colSums(psi^2))
    if (any(!is.finite(se) | se <= 0))
      return(data.frame(family = f, c_L = NA_real_, c_U = NA_real_, c_2 = NA_real_,
                        available = FALSE, stringsAsFactors = FALSE))
    z <- crossprod(psi, star) / se
    data.frame(family = f, c_L = q(apply(z, 2, max), .95),
               c_U = -q(apply(z, 2, min), .05), c_2 = q(apply(abs(z), 2, max), .95),
               available = TRUE, stringsAsFactors = FALSE)
  }))
  scale <- sqrt(colSums(fit$Psi^2))[selected + c(0L, G)]
  naive <- c(fit$beta_sub[[selected]], fit$beta_comp[[selected]])
  make <- function(method, centre) .fs_ff_rows(c("selected", "complement"), method,
    centre, scale, centre - scale * critical$c_L, centre + scale * critical$c_U,
    centre - scale * critical$c_2, centre + scale * critical$c_2, critical$c_L)
  structure(list(critical = critical,
                 intervals = rbind(make("Simultaneous", naive), make("MR-simultaneous", mr)),
                 selected_index = selected), class = "fs_ff_simultaneous")
}

# ---------------------------------------------------------------------------
# F7. Gaussian GH root (v15 eq. 2.6)
# ---------------------------------------------------------------------------

#' Gaussian Guo-He (GH) adjustment and lower bound for a fixed family
#'
#' For each column \eqn{\xi_b} of the observed bank, with
#' \eqn{D_b = \Psi^\top \xi_b} over the subgroup coordinates, the modified
#' bootstrap root is
#' \deqn{root_b = \max_{g}\{D_{g,b} - \lambda(\hat\beta_{\hat H} - \hat\beta_g)\},
#'   \qquad \lambda = n^{r - 1/2}}
#' (v15 eq. 2.6), the maximum taken over subgroup coordinates with a finite
#' coefficient and finite contributions. The adjustment is the mean root, the
#' GH estimate is \eqn{\hat\beta_{\hat H}} minus the adjustment, and the
#' nominal 95% lower bound is \eqn{\hat\beta_{\hat H} - q_{0.95}(root)}
#' (type-1 quantile).
#'
#' @param fit Output of [fs_ff_fit()].
#' @param selected Index \eqn{\hat H} of the selected subgroup.
#' @param observed_bank n x M matrix of standard normal subject multipliers.
#' @param r Exponent \eqn{0 < r < 1/2}; default 1/12 (v15 line 285).
#' @param n Sample size used in \eqn{\lambda}; default `nrow(fit$Psi)`.
#' @return A list of class `fs_ff_gh` with `lambda`, `roots` (length M),
#'   `adjustment`, `estimate`, `lower_95`, `quantile_95` and `selected_index`.
#' @export
fs_ff_gh <- function(fit, selected, observed_bank, r = 1 / 12, n = nrow(fit$Psi)) {
  G <- .fs_ff_check_fit(fit)
  stopifnot(length(selected) == 1L, !is.na(selected), selected %in% seq_len(G),
            is.numeric(r), length(r) == 1L, r > 0, r < 0.5,
            is.numeric(n), length(n) == 1L, n > 0)
  observed_bank <- .fs_ff_bank(observed_bank, "observed_bank", nrow(fit$Psi), 1L)
  psi <- fit$Psi[, seq_len(G), drop = FALSE]
  use <- which(is.finite(fit$beta_sub) & colSums(!is.finite(psi)) == 0L)
  if (!selected %in% use) stop("The selected coordinate is not fitted", call. = FALSE)
  lambda <- n^(r - 0.5)
  beta_h <- fit$beta_sub[[selected]]
  D <- crossprod(psi[, use, drop = FALSE], observed_bank)
  shift <- lambda * (beta_h - fit$beta_sub[use])
  roots <- apply(D - shift, 2, max)
  adj <- mean(roots)
  q95 <- .fs_ff_engine()$mr_exp_mr_calibration_quantile(roots, 0.95)
  structure(list(lambda = lambda, roots = roots, adjustment = adj,
                 estimate = beta_h - adj, lower_95 = beta_h - q95,
                 quantile_95 = q95, selected_index = selected),
            class = "fs_ff_gh")
}
