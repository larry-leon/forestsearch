# DINA's fixed-baseline family retains every size-qualified rule, including
# distinct rules with identical memberships. Native insertion order breaks ties.
mr_exp_dina_selector <- function(size, discovery_floor, effect_floor,
                                 log_scale=TRUE, sg_focus="hr",
                                 selection_rule="neighborhood", effect_neighborhood=.10) {
  native <- asNamespace("forestsearch")
  sg_focus <- native$.normalize_sg_focus(sg_focus)
  stopifnot(sg_focus %in% native$.FS_SG_FOCUS_CANONICAL,
            is.numeric(size), all(is.finite(size) & size > 0),
            length(discovery_floor) == 1L, is.finite(discovery_floor),
            is.null(effect_floor) || (length(effect_floor) == 1L && is.finite(effect_floor)))
  native$.validate_effect_neighborhood(effect_neighborhood)
  native$.validate_selection_rule(selection_rule, sg_focus, effect_neighborhood)
  function(clinical, discovery) {
    stopifnot(is.matrix(clinical), is.matrix(discovery), identical(dim(clinical), dim(discovery)),
              nrow(clinical) == length(size))
    vapply(seq_len(ncol(clinical)), function(j) {
      ok <- which(is.finite(discovery[, j]) & discovery[, j] >= discovery_floor)
      if (!length(ok)) return(NA_integer_)
      score <- clinical[, j]
      scorable <- ok[is.finite(score[ok])]
      if (length(scorable)) {
        ok <- scorable
        if (!is.null(effect_floor)) ok <- ok[score[ok] >= effect_floor]
        if (!length(ok)) return(NA_integer_)
      } else {
        # The native wrapper retains the DINA winner when every qualified
        # clinical fit fails. Its clinical endpoint can then be unavailable.
        score <- discovery[, j]
      }
      eff <- score[ok]
      if (log_scale) eff <- exp(eff)
      if (sg_focus %in% c("hrMaxSG", "hrMinSG")) {
        band <- native$.compute_inclusion_band(eff, size[ok], selection_rule, effect_neighborhood)
      } else band <- integer(length(ok))
      size_order <- switch(sg_focus, maxSG=-size[ok], hrMaxSG=-size[ok],
                           minSG=size[ok], hrMinSG=size[ok], integer(length(ok)))
      ok[order(-band, size_order, -eff, ok)[1L]]
    }, integer(1))
  }
}

# Case-weight derivative of an ordinary DINA GLM coefficient vector. Baseline
# covariates, candidate membership, the evaluation averages and fold assignment
# are fixed. Each fold contributes equally, as in dina_fit(). Training-subject
# perturbations affect propensity AND outcome nuisance fits. Derivatives use
# inverses of summed information, so rows already carry the 1/n scaling.
mr_exp_dina_glm_derivative <- function(X, y, w, family, folds, native_beta) {
  A <- cbind(1, X)
  N <- nrow(A)
  p <- ncol(A)
  psi <- matrix(0, N, p)
  beta_sum <- numeric(p)
  binary <- identical(family, "binomial")
  outcome_family <- if (binary) stats::binomial() else stats::gaussian()
  # One unweighted canonical-link fit and its case-weight derivative.
  fit_reg <- function(design, response, model, offset=NULL) {
    obj <- stats::glm.fit(design, response, offset=offset, family=model)
    if (!obj$converged || obj$rank != ncol(design) || any(!is.finite(obj$coefficients)))
      stop("DINA derivative requires converged full-rank fits")
    mu <- obj$fitted.values
    if (model$family == "binomial" && any(mu <= 1e-8 | mu >= 1-1e-8))
      stop("DINA derivative requires interior binomial fits")
    inv <- solve(crossprod(design, design * model$variance(mu)))
    list(beta=obj$coefficients, residual=response-mu, variance=model$variance(mu), inv=inv,
         psi=(design * (response-mu)) %*% inv)
  }
  for (k in seq_along(folds$test)) {
    tr <- folds$train[[k]]
    te <- folds$test[[k]]
    x <- A[te, , drop=FALSE]
    propensity <- fit_reg(A[tr, , drop=FALSE], w[tr], stats::binomial())
    e <- plogis(drop(x %*% propensity$beta))
    if (any(e <= 1e-8 | e >= 1-1e-8)) stop("Held-out DINA propensity enters clipping range")
    if (binary) {
      i0 <- tr[w[tr] == 0L]
      i1 <- tr[w[tr] == 1L]
      outcome0 <- fit_reg(A[i0, , drop=FALSE], y[i0], outcome_family)
      outcome1 <- fit_reg(A[i1, , drop=FALSE], y[i1], outcome_family)
      eta0 <- drop(x %*% outcome0$beta)
      eta1 <- drop(x %*% outcome1$beta)
      mu0 <- plogis(eta0)
      mu1 <- plogis(eta1)
      if (any(c(mu0, mu1) <= 1e-8 | c(mu0, mu1) >= 1-1e-8))
        stop("Held-out DINA nuisance prediction enters clipping range")
      v0 <- mu0*(1-mu0)
      v1 <- mu1*(1-mu1)
      num <- e*v1
      den <- num + (1-e)*v0 + 1e-6   # native dina_fit() default eps
      a <- num/den
      nu <- a*eta1 + (1-a)*eta0
      # d(a)/d(linear predictor) for propensity and two arm regressions.
      da <- list(e*(1-e)*v1*(v0+1e-6)/den^2,
                 -a*(1-e)*v0*(1-2*mu0)/den,
                 (1-a)*e*v1*(1-2*mu1)/den)
      dnu <- Map(function(v, direct) (eta1-eta0)*v + direct,
                 da, list(0, 1-a, a))
      nuisance <- list(propensity, outcome0, outcome1)
      indices <- list(tr, i0, i1)
    } else {
      outcome <- fit_reg(A[tr, , drop=FALSE], y[tr], outcome_family)
      a <- e
      nu <- drop(x %*% outcome$beta)
      da <- list(e*(1-e), 0)
      dnu <- list(0, 1)
      nuisance <- list(propensity, outcome)
      indices <- list(tr, tr)
    }
    r <- w[te]-a
    target <- fit_reg(x*r, y[te], outcome_family, nu)
    beta_sum <- beta_sum + target$beta
    psi[te, ] <- psi[te, , drop=FALSE] + target$psi
    tau <- drop(x %*% target$beta)
    for (j in seq_along(indices)) {
      # Differentiate sum_i x_i r_i (y_i - mu_i) at fixed target beta.
      slope <- -da[[j]]*target$residual - r*target$variance*(dnu[[j]]-da[[j]]*tau)
      jac <- crossprod(x, x*slope)
      ids <- indices[[j]]
      psi[ids, ] <- psi[ids, , drop=FALSE] + nuisance[[j]]$psi %*% jac %*% target$inv
    }
  }
  K <- length(folds$test)
  if (max(abs(beta_sum/K-native_beta)) > 1e-7)
    stop("Reconstructed DINA coefficient disagrees with the supplied native fit")
  if (any(!is.finite(psi))) stop("DINA derivative contains non-finite subject contributions")
  psi/K
}

# Fit the same ordinary DINA model used by the public effect-ranking route.
# hr.threshold is the positive ratio-scale floor (HR/OR); effect.threshold is
# the resolved identity-scale threshold for MD. The public wrapper records
# effect.threshold = hr.threshold for ratio measures.
mr_exp_dina_collect <- function(data, variables, spec, id.name, n.min, hr.threshold,
                                effect.threshold=hr.threshold, sg_focus="hr",
                                selection_rule="neighborhood", effect_neighborhood=.10,
                                dina_args=list(), seed=1L) {
  native <- asNamespace("forestsearch")
  stopifnot(is.data.frame(data), nrow(data)>0L, id.name %in% names(data),
            all(variables %in% names(data)), length(variables)>0L, !anyDuplicated(variables),
            n.min == as.integer(n.min), n.min>=1, n.min<=nrow(data))
  ids <- as.character(data[[id.name]])
  stopifnot(!anyNA(ids), all(nzchar(ids)), !anyDuplicated(ids))
  allowed <- c("seed","n_folds","cens_type","cens_params","grid_probs","max_depth","select_statistic")
  if (!all(names(dina_args) %in% allowed)) stop("Unsupported DINA collector setting")
  if (is.null(dina_args$select_statistic)) dina_args$select_statistic <- "effect"
  da <- native$.resolve_dina_args(dina_args, spec$outcome_type, n.min, seed)
  if (da$select$select_statistic != "effect") stop("This collector requires DINA effect ranking")
  measures <- c(continuous="MD", binary="OR", survival="HR")
  if (!spec$outcome_type %in% names(measures) ||
      !identical(spec$effect_measure, unname(measures[spec$outcome_type])))
    stop("DINA replay supports continuous MD, binary OR and survival HR")
  data <- native$.coerce_covariates_numeric(as.data.frame(data), variables)
  cols <- c(variables, spec$outcome.name, spec$treat.name, spec$event.name, spec$adjust_covariates)
  stopifnot(all(cols %in% names(data)), all(complete.cases(data[, cols, drop=FALSE])),
            all(data[[spec$treat.name]] %in% 0:1))
  family <- da$fit$family
  ratio <- family != "gaussian"
  if (ratio && (length(hr.threshold) != 1L || !is.finite(hr.threshold) ||
                hr.threshold <= 0 || !isTRUE(all.equal(effect.threshold, hr.threshold))))
    stop("Ratio-scale DINA replay requires one positive hr.threshold and a matching effect.threshold")
  discovery_floor <- if (ratio) log(hr.threshold) else effect.threshold
  admission <- native$.fs_resolve_admission(sg_focus, "dina", discovery_floor)
  if (is.null(da$fit$seed) && !identical(as.integer(da$fit$n_folds), 1L))
    stop("Record a DINA seed to reproduce the folds")
  sign <- native$.dina_tau_sign(spec$outcome_type, !identical(spec$adverse_outcome, FALSE))
  status <- if (family == "cox") spec$event.name else NULL
  learner <- do.call(native$dina, c(list(df=data, outcome=spec$outcome.name,
    treatment=spec$treat.name, covariates=variables, status=status), da$fit))
  X <- native$.dina_extract_X_from_df(data, variables)
  beta <- stats::coef(learner)
  if (any(!is.finite(beta))) stop("DINA discovery fit has unavailable coefficients")
  tau <- sign * as.numeric(beta[1L] + X %*% beta[-1L])
  # Direct native collectors accept -Inf, unlike exported dina_subgroup().
  s <- native$.dina_collect_candidates(X, tau, variables, -Inf, n.min, "both")
  tab <- data.frame(v1=variables[s$j], d1=s$direction, c1=s$threshold,
                    v2=rep(NA_character_, length(s$j)), d2=NA_character_, c2=NA_real_,
                    size=s$n_subgroup, score=s$mean_tau)
  if (da$select$max_depth == 2L) {
    d <- native$.dina_collect_candidates_depth2(X,tau,variables,-Inf,n.min,"both",da$select$grid_probs)
    tab <- rbind(tab, data.frame(v1=variables[d$j1], d1=d$dir1, c1=d$q1,
      v2=variables[d$j2], d2=d$dir2, c2=d$q2, size=d$n_subgroup, score=d$mean_tau))
  }
  candidates <- native$.fs_mr_family_from_table(data, tab, op_right=">=", n_min=n.min)
  stopifnot(length(candidates)==nrow(tab), all(lengths(candidates)==tab$size))
  fit <- mr_exp_learner_fit(data, candidates, spec, ids)
  value <- setNames(tab$score, names(candidates))
  selector <- mr_exp_dina_selector(tab$size, discovery_floor, admission$effect_floor,
    ratio, sg_focus, selection_rule, effect_neighborhood)
  winner <- selector(matrix(fit$rank_beta, ncol=1L), matrix(value, ncol=1L))
  K <- learner$n_folds
  all_ids <- seq_len(nrow(data))
  folds <- if (K==1L) list(train=list(all_ids), test=list(all_ids)) else
    native$.dina_make_folds(nrow(data), K, da$fit$seed)
  discovery <- NULL
  contribution_status <- "Unavailable for Cox: supported configuration requires cens_type='unknown' and two fixed folds"
  derivative <- NULL
  if (family %in% c("gaussian", "binomial")) {
    derivative <- tryCatch(mr_exp_dina_glm_derivative(X, data[[spec$outcome.name]],
      data[[spec$treat.name]], family, folds, beta), error=identity)
  } else if (family == "cox" && K == 2L && identical(da$fit$cens_type, "unknown")) {
    if (exists("mr_exp_dina_cox_derivative", mode="function")) {
      derivative <- tryCatch(mr_exp_dina_cox_derivative(X, data[[spec$outcome.name]],
        data[[status]], data[[spec$treat.name]], folds, beta), error=identity)
    } else {
      contribution_status <- "Unavailable: source mr_exp_dina_cox_replay.R for fitted Cox contributions"
    }
  }
  if (inherits(derivative, "error")) {
    contribution_status <- paste("Unavailable:", conditionMessage(derivative))
  } else if (!is.null(derivative)) {
    # Each direction is the derivative of sign * (1, mean X_g) beta.
    means <- vapply(candidates, function(ix) c(1, colMeans(X[ix, , drop=FALSE])),
                    numeric(ncol(X)+1L))
    psi <- sign*derivative %*% means
    dimnames(psi) <- list(ids, names(value))
    discovery <- list(value=value, Psi=psi)
    contribution_status <- "Available: fixed-baseline, fixed-fold case-weight derivative"
  }
  tab$id <- names(candidates)
  list(fit=fit, selector=selector, discovery_value=value, discovery=discovery,
       contribution_status=contribution_status, winner=winner, subject_id=ids, ledger=tab,
       discovery_floor=discovery_floor, effect_floor=admission$effect_floor, orientation=sign,
       learner=learner, folds=folds, resolved_fit=da$fit)
}
