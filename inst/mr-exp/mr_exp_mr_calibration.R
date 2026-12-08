# Experimental first-level and iterated MR/IJ calibration for two fixed Cox/GLM
# candidates. All perturbations use observed-data influence contributions.

mr_exp_mr_calibration_fit <- function(data, candidates, spec) {
  assemble <- utils::getFromNamespace(".fs_mr_assemble", "forestsearch")
  pieces <- utils::getFromNamespace(".fs_mr_pieces", "forestsearch")
  if (!is.data.frame(data)) data <- as.data.frame(data)
  if (!is.list(candidates) || length(candidates) != 2L ||
      is.null(names(candidates)) || anyNA(names(candidates)) ||
      any(!nzchar(names(candidates))) || anyDuplicated(names(candidates))) {
    stop("`candidates` must be a uniquely named family of exactly two subgroups",
         call. = FALSE)
  }
  fitted <- assemble(data, candidates, spec)
  if (length(fitted$names) != 2L || ncol(fitted$B) != 2L ||
      any(!is.finite(fitted$beta_hat)) || any(!is.finite(fitted$B)) ||
      any(!is.finite(fitted$sigma_D)) || any(fitted$sigma_D <= 0)) {
    stop("both fixed subgroup candidates must have finite fits and influences",
         call. = FALSE)
  }
  N <- nrow(data)
  beta_comp <- se_comp <- rep(NA_real_, 2L)
  B_comp <- matrix(0, N, 2L, dimnames = list(NULL, names(candidates)))
  comp_members <- vector("list", 2L)
  for (g in seq_len(2L)) {
    ix <- as.integer(candidates[[g]])
    if (anyNA(ix) || anyDuplicated(ix) || any(ix < 1L | ix > N))
      stop("candidate row indices must be unique valid positions", call. = FALSE)
    comp <- setdiff(seq_len(N), ix)
    comp_members[[g]] <- comp
    pc <- tryCatch(pieces(data[comp, , drop = FALSE], spec), error = function(e) NULL)
    if (is.null(pc) || length(pc$dfbeta) != length(comp) ||
        any(!is.finite(pc$dfbeta)) || !is.finite(pc$beta_hat) ||
        !is.finite(pc$sigma_D) || pc$sigma_D <= 0) {
      stop(sprintf("complement fit failed for candidate '%s'", names(candidates)[g]),
           call. = FALSE)
    }
    B_comp[comp, g] <- pc$dfbeta
    beta_comp[[g]] <- pc$beta_hat
    se_comp[[g]] <- pc$sigma_D
  }
  B_sub <- fitted$B
  colnames(B_sub) <- names(candidates)
  colnames(B_comp) <- paste0(names(candidates), "^c")
  Psi <- cbind(B_sub, B_comp)
  list(data = data, candidates = candidates, spec = spec,
       labels = names(candidates), beta_sub = fitted$beta_hat,
       beta_comp = beta_comp, B_sub = B_sub, B_comp = B_comp,
       Psi = Psi, covariance = crossprod(Psi),
       se_sub = fitted$sigma_D, se_comp = se_comp,
       log_scale = fitted$log_scale, complement_members = comp_members)
}

mr_exp_mr_calibration_validate_bank <- function(x, name, n, minimum) {
  if (!is.matrix(x) || !is.numeric(x) || nrow(x) != n ||
      ncol(x) < minimum || any(!is.finite(x))) {
    stop(sprintf("`%s` must be a finite numeric matrix with %d rows and >= %d columns",
                 name, n, minimum), call. = FALSE)
  }
  storage.mode(x) <- "double"
  x
}

mr_exp_mr_calibration_state_bank <- function(fit, beta_sub_parent,
                                             beta_comp_parent,
                                             xi_perturb, xi_mr,
                                             parent_selected = NULL) {
  select <- utils::getFromNamespace(".fs_mr_select", "forestsearch")
  ij_var <- utils::getFromNamespace(".fs_mr_ij_var", "forestsearch")
  se_from_ij <- utils::getFromNamespace(".fs_mr_se_from_ij", "forestsearch")
  N <- nrow(fit$Psi)
  xi_perturb <- mr_exp_mr_calibration_validate_bank(xi_perturb,
    "xi_perturb", N, 1L)
  xi_mr <- mr_exp_mr_calibration_validate_bank(xi_mr, "xi_mr", N, 2L)
  beta_sub_parent <- as.numeric(beta_sub_parent)
  beta_comp_parent <- as.numeric(beta_comp_parent)
  if (length(beta_sub_parent) != 2L || length(beta_comp_parent) != 2L ||
      any(!is.finite(c(beta_sub_parent, beta_comp_parent)))) {
    stop("parent subgroup and complement coefficient vectors must be finite length two",
         call. = FALSE)
  }
  use_idx <- seq_len(ncol(xi_mr))
  perturb_sub <- crossprod(fit$B_sub, xi_perturb)
  perturb_comp <- crossprod(fit$B_comp, xi_perturb)
  mr_sub <- crossprod(fit$B_sub, xi_mr)
  mr_comp <- crossprod(fit$B_comp, xi_mr)
  choose <- function(beta) select(beta = beta, zcons = NULL,
    sizes = c(length(fit$candidates[[1L]]), length(fit$candidates[[2L]])),
    passers = 1:2, rule = "maxeff", nbhd = 0.10,
    selection_rule = "neighborhood", log_scale = fit$log_scale)
  H <- max.col(t(sweep(perturb_sub, 1L, beta_sub_parent, "+")),
              ties.method = "first")
  out <- vector("list", ncol(xi_perturb))
  for (b in seq_len(ncol(xi_perturb))) {
    beta_sub_child <- beta_sub_parent + perturb_sub[, b]
    beta_comp_child <- beta_comp_parent + perturb_comp[, b]
    h <- H[[b]]
    beta_sub_inner <- sweep(mr_sub, 1L, beta_sub_child, "+")
    H_inner <- max.col(t(beta_sub_inner), ties.method = "first")
    dsub_sel <- mr_sub[cbind(H_inner, use_idx)]
    dsub_fix <- mr_sub[h, use_idx]
    dcomp_sel <- mr_comp[cbind(H_inner, use_idx)]
    dcomp_fix <- mr_comp[h, use_idx]
    ok_sub <- which(is.finite(dsub_sel) & is.finite(dsub_fix))
    ok_comp <- which(is.finite(dcomp_sel) & is.finite(dcomp_fix))

    if (length(ok_sub) < 2L || length(ok_comp) < 2L) {
      out[[b]] <- data.frame(draw = b, status = "unusable",
        selected_index = h, selected_label = fit$labels[[h]],
        beta_sub_parent_reference = beta_sub_parent[[h]],
        beta_comp_parent_reference = beta_comp_parent[[h]],
        mr_sub = NA_real_, mr_comp = NA_real_, T_sub = NA_real_, T_comp = NA_real_,
        bias_sub_selection = NA_real_, bias_sub_fixed = NA_real_,
        bias_comp_selection = NA_real_, bias_comp_fixed = NA_real_,
        ij_sub_raw = NA_real_, ij_sub_corrected = NA_real_,
        ij_sub_used = NA_real_, ij_sub_se = NA_real_, ij_sub_source = NA_character_,
        ij_comp_raw = NA_real_, ij_comp_corrected = NA_real_,
        ij_comp_used = NA_real_, ij_comp_se = NA_real_, ij_comp_source = NA_character_,
        n_inner_sub = length(ok_sub), n_inner_comp = length(ok_comp),
        reselected = if (is.null(parent_selected)) NA else h != parent_selected,
        stringsAsFactors = FALSE)
      next
    }

    bsub1 <- mean(dsub_sel[ok_sub]); bsub2 <- mean(dsub_fix[ok_sub])
    bcomp1 <- mean(dcomp_sel[ok_comp]); bcomp2 <- mean(dcomp_fix[ok_comp])
    mr_sub_est <- beta_sub_child[[h]] - bsub1 - bsub2
    mr_comp_est <- beta_comp_child[[h]] - bcomp1 - bcomp2
    rsub <- rep(NA_real_, ncol(xi_mr))
    rcomp <- rep(NA_real_, ncol(xi_mr))
    rsub[ok_sub] <- (bsub1 + bsub2) - dsub_sel[ok_sub] - dsub_fix[ok_sub]
    rcomp[ok_comp] <- (bcomp1 + bcomp2) - dcomp_sel[ok_comp] - dcomp_fix[ok_comp]
    ij_sub <- ij_var(xi_mr, rsub, ok_sub)
    ij_comp <- ij_var(xi_mr, rcomp, ok_comp)
    se_sub <- se_from_ij(ij_sub, fit$se_sub[[h]])
    se_comp <- se_from_ij(ij_comp, fit$se_comp[[h]])
    ok_state <- is.finite(se_sub$se) && se_sub$se > 0 &&
      is.finite(se_comp$se) && se_comp$se > 0
    out[[b]] <- data.frame(
      draw = b, status = if (ok_state) "ok" else "unusable",
      selected_index = h, selected_label = fit$labels[[h]],
      beta_sub_parent_reference = beta_sub_parent[[h]],
      beta_comp_parent_reference = beta_comp_parent[[h]],
      mr_sub = mr_sub_est, mr_comp = mr_comp_est,
      T_sub = if (ok_state) (mr_sub_est - beta_sub_parent[[h]]) / se_sub$se else NA_real_,
      T_comp = if (ok_state) (mr_comp_est - beta_comp_parent[[h]]) / se_comp$se else NA_real_,
      bias_sub_selection = bsub1, bias_sub_fixed = bsub2,
      bias_comp_selection = bcomp1, bias_comp_fixed = bcomp2,
      ij_sub_raw = ij_sub$tilde_V, ij_sub_corrected = ij_sub$hat_V,
      ij_sub_used = se_sub$var, ij_sub_se = se_sub$se,
      ij_sub_source = se_sub$source,
      ij_comp_raw = ij_comp$tilde_V, ij_comp_corrected = ij_comp$hat_V,
      ij_comp_used = se_comp$var, ij_comp_se = se_comp$se,
      ij_comp_source = se_comp$source,
      n_inner_sub = ij_sub$B_ok, n_inner_comp = ij_comp$B_ok,
      reselected = if (is.null(parent_selected)) NA else h != parent_selected,
      stringsAsFactors = FALSE)
  }
  ans <- do.call(rbind, out)
  rownames(ans) <- NULL
  ans
}

mr_exp_mr_calibration_quantile <- function(x, p) {
  x <- x[is.finite(x)]
  if (!length(x) || length(p) != 1L || is.na(p) || p < 0 || p > 1)
    return(NA_real_)
  unname(stats::quantile(x, probs = p, type = 1, names = FALSE))
}

mr_exp_mr_calibration_simultaneous <- function(fit, xi) {
  xi <- mr_exp_mr_calibration_validate_bank(xi, "xi_sim", nrow(fit$Psi), 20L)
  se <- c(fit$se_sub, fit$se_comp)
  delta <- crossprod(fit$Psi, xi)
  z <- t(sweep(delta, 1L, se, "/"))
  list(lower_critical = mr_exp_mr_calibration_quantile(apply(z, 1L, max), 0.95),
       upper_critical = -mr_exp_mr_calibration_quantile(apply(z, 1L, min), 0.05),
       two_sided_critical = mr_exp_mr_calibration_quantile(apply(abs(z), 1L, max), 0.95),
       n_draws = ncol(xi), scale_sub = fit$se_sub,
       scale_comp = fit$se_comp)
}

mr_exp_mr_calibration_interval_rows <- function(fit, observed, q_f1,
                                                q_iter, sim, level = 0.95) {
  z_one <- stats::qnorm(level)
  z_two <- stats::qnorm(1 - (1 - level) / 2)
  H <- observed$selected_index
  target_info <- list(
    selected = list(naive = fit$beta_sub[[H]], mr = observed$sub_mr,
      ij = observed$sub_ij_se, model = fit$se_sub[[H]]),
    complement = list(naive = fit$beta_comp[[H]], mr = observed$comp_mr,
      ij = observed$comp_ij_se, model = fit$se_comp[[H]])
  )
  rows <- list()
  for (target in names(target_info)) {
    x <- target_info[[target]]
    q <- q_f1[[target]]
    qi <- q_iter[[target]]
    sim_low_scale <- if (target == "selected") sim$scale_sub[[H]] else sim$scale_comp[[H]]
    add <- function(method, lower, upper, lower2, upper2, critical = NA_real_) {
      rows[[length(rows) + 1L]] <<- data.frame(
        target = target, method = method, estimate_naive = x$naive,
        estimate_mr = x$mr, model_se = x$model, ij_se = x$ij,
        lower_95 = lower, upper_95 = upper,
        lower_95_two_sided = lower2, upper_95_two_sided = upper2,
        width_95_two_sided = upper2 - lower2,
        lower_distance_from_mr = x$mr - lower,
        upper_distance_from_mr = upper - x$mr,
        critical_value = critical, stringsAsFactors = FALSE)
    }
    add("Simultaneous", x$naive - sim$lower_critical * sim_low_scale,
        x$naive + sim$upper_critical * sim_low_scale,
        x$naive - sim$two_sided_critical * sim_low_scale,
        x$naive + sim$two_sided_critical * sim_low_scale,
        sim$lower_critical)
    add("MR-shifted simultaneous", x$mr - sim$lower_critical * sim_low_scale,
        x$mr + sim$upper_critical * sim_low_scale,
        x$mr - sim$two_sided_critical * sim_low_scale,
        x$mr + sim$two_sided_critical * sim_low_scale,
        sim$lower_critical)
    add("Naive unadjusted", x$naive - z_one * x$model,
        x$naive + z_one * x$model,
        x$naive - z_two * x$model, x$naive + z_two * x$model, z_one)
    add("Original normal MR-IJ", x$mr - z_one * x$ij,
        x$mr + z_one * x$ij,
        x$mr - z_two * x$ij, x$mr + z_two * x$ij, z_one)
    add("Nested MR calibrated IJ", x$mr - x$ij * q[["0.95"]],
        x$mr - x$ij * q[["0.05"]],
        x$mr - x$ij * q[["0.975"]], x$mr - x$ij * q[["0.025"]],
        q[["0.95"]])
    if (!is.null(q_iter)) add("Iterated calibrated IJ", x$mr - x$ij * qi[["0.95"]],
        x$mr - x$ij * qi[["0.05"]],
        x$mr - x$ij * qi[["0.975"]], x$mr - x$ij * qi[["0.025"]],
        qi[["0.95"]])
  }
  do.call(rbind, rows)
}

mr_exp_mr_calibration_observed <- function(fit, selected_members, draws_observed, seed_observed) {
  data <- fit$data
  spec <- fit$spec
  candidates <- fit$candidates
  fs_mr <- getExportedValue("forestsearch", "fs_mr_inference")
  obs <- fs_mr(df = data, candidates = candidates, spec = spec,
    selected_members = selected_members,
    admission = list(effect_floor = NULL, consistency = NULL),
    reselection = "maxeff", draws = as.integer(draws_observed),
    multiplier = "gaussian", include_complement = TRUE,
    ci_method = "ij", ij_residual = "two_term", seed = seed_observed,
    return_reselection = TRUE)
  if (is.null(obs$selected_index) || is.na(obs$selected_index) ||
      is.null(obs$complement$debiased$est)) {
    stop("observed-data MR/IJ or its selected complement is unavailable",
         call. = FALSE)
  }
  H <- obs$selected_index
  if (!setequal(candidates[[H]], selected_members))
    stop("observed selected identity does not match `selected_members`",
         call. = FALSE)
  working <- function(x) if (fit$log_scale) log(x) else x
  observed <- list(selected_index = H,
    sub_mr = working(obs$debiased$est), sub_ij_se = obs$debiased$se_ij,
    sub_ij_var = obs$debiased$var_ij, sub_ij_source = obs$debiased$ij_source,
    sub_naive = working(obs$naive$est), sub_selection_bias = obs$selection_bias,
    sub_fixed_bias = obs$fixed_bias,
    comp_mr = working(obs$complement$debiased$est),
    comp_ij_se = obs$complement$debiased$se_ij,
    comp_ij_var = obs$complement$debiased$var_ij,
    comp_ij_source = obs$complement$debiased$ij_source,
    comp_naive = working(obs$complement$naive$est),
    comp_selection_bias = obs$complement$selection_bias,
    comp_fixed_bias = obs$complement$fixed_bias,
    source_package = "fs_mr_inference(ci_method='ij', ij_residual='two_term')")
  observed
}

mr_exp_mr_calibrate_dataset <- function(data, candidates, spec,
                                        selected_members,
                                        xi_star, xi_mr_star,
                                        xi_cond, xi_mr_cond,
                                        draws_observed = 500L,
                                        seed_observed = 1L) {
  fit <- mr_exp_mr_calibration_fit(data, candidates, spec)
  observed <- mr_exp_mr_calibration_observed(fit, selected_members, draws_observed, seed_observed)
  H <- observed$selected_index

  xi_star <- mr_exp_mr_calibration_validate_bank(xi_star, "xi_star", nrow(data), 20L)
  xi_mr_star <- mr_exp_mr_calibration_validate_bank(xi_mr_star,
    "xi_mr_star", nrow(data), 2L)
  xi_cond <- mr_exp_mr_calibration_validate_bank(xi_cond, "xi_cond", nrow(data), 2L)
  xi_mr_cond <- mr_exp_mr_calibration_validate_bank(xi_mr_cond,
    "xi_mr_cond", nrow(data), 2L)

  f1 <- mr_exp_mr_calibration_state_bank(fit, fit$beta_sub, fit$beta_comp,
    xi_star, xi_mr_star, parent_selected = H)
  f1_ok <- f1$status == "ok" & is.finite(f1$T_sub) & is.finite(f1$T_comp)
  if (sum(f1_ok) < 20L) stop("fewer than 20 usable first-level draws")
  delta_star_sub <- crossprod(fit$B_sub, xi_star)
  delta_star_comp <- crossprod(fit$B_comp, xi_star)
  U_sub <- U_comp <- rep(NA_real_, nrow(f1))
  reselect_cond <- rep(NA_real_, nrow(f1))
  for (b in which(f1_ok)) {
    parent_sub <- fit$beta_sub + delta_star_sub[, b]
    parent_comp <- fit$beta_comp + delta_star_comp[, b]
    f2b <- mr_exp_mr_calibration_state_bank(fit, parent_sub, parent_comp,
      xi_cond, xi_mr_cond, parent_selected = f1$selected_index[[b]])
    ok2 <- f2b$status == "ok" & is.finite(f2b$T_sub) & is.finite(f2b$T_comp)
    if (sum(ok2) >= 2L) {
      U_sub[[b]] <- mean(f2b$T_sub[ok2] <= f1$T_sub[[b]])
      U_comp[[b]] <- mean(f2b$T_comp[ok2] <= f1$T_comp[[b]])
      reselect_cond[[b]] <- mean(f2b$reselected[ok2], na.rm = TRUE)
    }
  }
  usable_sub <- which(is.finite(U_sub) & f1_ok)
  usable_comp <- which(is.finite(U_comp) & f1_ok)
  if (length(usable_sub) < 20L || length(usable_comp) < 20L)
    stop("fewer than 20 usable conditional prepivot transforms for a target")
  probs <- c(0.95, 0.05, 0.975, 0.025)
  q_f1 <- list(selected = vapply(probs, function(p)
    mr_exp_mr_calibration_quantile(f1$T_sub[f1_ok], p), numeric(1)),
    complement = vapply(probs, function(p)
      mr_exp_mr_calibration_quantile(f1$T_comp[f1_ok], p), numeric(1)))
  q_iter <- list(selected = vapply(probs, function(p) {
      gq <- mr_exp_mr_calibration_quantile(U_sub[usable_sub], p)
      mr_exp_mr_calibration_quantile(f1$T_sub[f1_ok], gq)
    }, numeric(1)),
    complement = vapply(probs, function(p) {
      gq <- mr_exp_mr_calibration_quantile(U_comp[usable_comp], p)
      mr_exp_mr_calibration_quantile(f1$T_comp[f1_ok], gq)
    }, numeric(1)))
  names(q_f1$selected) <- names(q_f1$complement) <-
    names(q_iter$selected) <- names(q_iter$complement) <-
      c("0.95", "0.05", "0.975", "0.025")

  # The same shared-subject first-level multiplier bank supplies the max-t
  # critical values. It covers both candidates and both induced complements.
  sim <- mr_exp_mr_calibration_simultaneous(fit, xi_star)
  intervals <- mr_exp_mr_calibration_interval_rows(fit, observed, q_f1,
                                                    q_iter, sim)
  # Guard that the shifted/unshifted simultaneous procedures share the exact
  # critical values and model-SE scale for each target.
  for (target in c("selected", "complement")) {
    a <- intervals[intervals$target == target & intervals$method == "Simultaneous", ]
    b <- intervals[intervals$target == target & intervals$method == "MR-shifted simultaneous", ]
    stopifnot(identical(a$model_se, b$model_se),
              identical(a$critical_value, b$critical_value))
  }
  list(status = "ok", observed = observed, simultaneous = sim,
       intervals = intervals, first_level = f1,
       U_selected = U_sub, U_complement = U_comp,
       f1_quantiles = q_f1, iterated_quantiles = q_iter,
       diagnostics = list(
         n_f1 = nrow(f1), n_f1_usable = sum(f1_ok),
         n_f2_conditional = ncol(xi_cond),
         n_f2_usable_selected = length(usable_sub),
         n_f2_usable_complement = length(usable_comp),
         mean_conditional_reselection = mean(reselect_cond, na.rm = TRUE),
         ij_source_selected = table(factor(f1$ij_sub_source[f1_ok],
           levels = c("ij", "ij_raw", "wald_fallback"))),
         ij_source_complement = table(factor(f1$ij_comp_source[f1_ok],
           levels = c("ij", "ij_raw", "wald_fallback"))),
         selected_reselection_rate = mean(f1$reselected[f1_ok], na.rm = TRUE),
         no_second_level_distributional_replacement = FALSE))
}
