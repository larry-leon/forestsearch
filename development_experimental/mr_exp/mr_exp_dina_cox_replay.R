# Analytic subject-weight derivatives for the regular native Cox DINA route
# with two fixed folds and cens_type="unknown". There is one reconstruction of
# the observed nuisance and target fits per fold, shared by all multiplier draws.

# Efron's partial score with positive case weights is the weighted event sum
# minus the average case weight of the tied deaths times the sum of the m
# fractional risk-set means. The tie count m remains fixed under reweighting.
mr_exp_dina_cox_risk <- function(design, time, status, offset) {
  fit <- withCallingHandlers(
    survival::coxph(survival::Surv(time, status) ~ design + offset(offset) - 1,
                    ties = "efron", x = FALSE, y = TRUE),
    warning = function(w) stop("Irregular Cox fit: ", conditionMessage(w), call. = FALSE))
  beta <- as.numeric(stats::coef(fit))
  if (any(!is.finite(beta)) || !length(beta) || !any(status == 1L))
    stop("Cox derivative requires events and estimable coefficients")
  # Use coxph's fitted response so the risk sets include its timefix treatment
  # of nearly equal times. An additive constant in the linear predictor cancels.
  time <- fit$y[, 1L]
  lp <- fit$linear.predictors
  if (any(!is.finite(lp))) stop("Cox fit has a nonfinite linear predictor")
  risk_mass <- numeric(nrow(design))
  risk_contrast <- event_mean <- matrix(0, nrow(design), ncol(design))
  for (t in unique(time[status == 1L])) {
    deaths <- which(time == t & status == 1L)
    risk <- which(time >= t)
    z <- design[risk, , drop = FALSE]
    relative <- exp(lp[risk] - max(lp[risk]))
    tied <- time[risk] == t & status[risk] == 1L
    mean_sum <- numeric(ncol(z))
    for (j in seq_along(deaths)) {
      fraction <- (j - 1L) / length(deaths)
      mass <- relative * (1 - fraction * tied)
      prob <- mass / sum(mass)
      mu <- drop(crossprod(prob, z))
      mean_sum <- mean_sum + mu
      risk_mass[risk] <- risk_mass[risk] + prob
      risk_contrast[risk, ] <- risk_contrast[risk, , drop = FALSE] +
        prob * sweep(z, 2L, mu, "-")
    }
    event_mean[deaths, ] <- rep(mean_sum / length(deaths), each = length(deaths))
  }
  info <- crossprod(design, risk_contrast)
  inv <- chol2inv(chol((info + t(info)) / 2))
  if (max(abs(inv - fit$var)) > 1e-6 * max(1, abs(inv)))
    stop("Reconstructed Efron information disagrees with the native Cox fit")
  weight_score <- status * (design - event_mean) - risk_contrast
  list(beta = beta, inv = inv, derivative = weight_score %*% inv,
       martingale = status - risk_mass, risk_contrast = risk_contrast,
       center = unname(fit$means))
}

# A fitted binary nuisance. Rows of 'derivative' already include the inverse
# summed information, so multiplying them by unit-variance subject weights
# needs no extra division by the training or evaluation sample size.
mr_exp_dina_cox_logistic <- function(train, outcome, test) {
  fit <- withCallingHandlers(
    stats::glm.fit(train, outcome, family = stats::binomial()),
    warning = function(w) stop("Irregular logistic fit: ", conditionMessage(w), call. = FALSE))
  pred <- plogis(drop(test %*% fit$coefficients))
  mu <- fit$fitted.values
  if (!isTRUE(fit$converged) || fit$rank != ncol(train) || any(!is.finite(pred)) ||
      any(c(pred, mu) <= 1e-8 | c(pred, mu) >= 1 - 1e-8))
    stop("Cox DINA requires full-rank interior logistic nuisance models")
  info <- crossprod(train, train * (mu * (1 - mu)))
  list(value = pred, derivative = (train * (outcome - mu)) %*% chol2inv(chol(info)))
}

mr_exp_dina_cox_fold <- function(X, time, status, W, train, test, diagnostics = FALSE) {
  n <- nrow(X)
  A <- cbind(1, X)
  x <- A[test, , drop = FALSE]
  efit <- mr_exp_dina_cox_logistic(A[train, , drop = FALSE], W[train], x)
  cfit <- mr_exp_dina_cox_logistic(A[train, , drop = FALSE], status[train], x)
  e <- efit$value
  p_nc <- cfit$value

  # Default predict.coxph(type="lp") subtracts fit$means within each arm.
  # Binary/nocenter columns keep their zero reference under every weighting.
  # For all other columns the arm's weighted training mean also moves.
  arm <- function(w) {
    ids <- train[W[train] == w]
    z <- X[ids, , drop = FALSE]
    f <- mr_exp_dina_cox_risk(z, time[ids], status[ids], rep(0, length(ids)))
    new_z <- sweep(X[test, , drop = FALSE], 2L, f$center, "-")
    centered <- !vapply(seq_len(ncol(z)), function(j) all(z[, j] %in% c(-1, 0, 1)),
                        logical(1))
    reference_derivative <- -drop(sweep(z, 2L, f$center, "-") %*% (f$beta * centered)) /
      length(ids)
    # Factorize the N_arm x N_test predictor derivative into two thin matrices.
    list(ids = ids, value = drop(new_z %*% f$beta),
         coefficient = cbind(f$derivative, reference_derivative),
         prediction = cbind(new_z, 1))
  }
  zero <- arm(0)
  one <- arm(1)
  # Native "unknown" shares one censoring prediction between both arms. The
  # native epsilon makes the derivative through this common prediction nonzero.
  eps <- 1e-6
  den <- e * p_nc + (1 - e) * p_nc + eps
  a <- e * p_nc / den
  nu <- a * one$value + (1 - a) * zero$value
  z <- x * (W[test] - a)
  target <- mr_exp_dina_cox_risk(z, time[test], status[test], nu)
  tau <- drop(x %*% target$beta)
  # At fixed beta, dU = sum_i M_i dz_i - K_i (dnu_i + beta' dz_i),
  # where M_i is event_i minus accumulated risk mass, and K_i is the
  # accumulated risk-probability-weighted centered covariate row.
  kres <- target$risk_contrast
  score_a <- -x * target$martingale + kres * (tau - (one$value - zero$value))
  da_prop <- e * (1 - e) * p_nc / den
  da_cens <- e * eps * p_nc * (1 - p_nc) / den^2
  prop <- efit$derivative %*% crossprod(x, score_a * da_prop) %*% target$inv
  cens <- cfit$derivative %*% crossprod(x, score_a * da_cens) %*% target$inv
  arm_piece <- function(f, share) {
    f$coefficient %*% crossprod(f$prediction, -kres * share) %*% target$inv
  }
  ad0 <- arm_piece(zero, 1 - a)
  ad1 <- arm_piece(one, a)
  pad <- function(ids, value) {
    m <- matrix(0, n, ncol(value))
    m[ids, ] <- value
    m
  }
  derivative <- pad(train, prop + cens)
  derivative[zero$ids, ] <- derivative[zero$ids, , drop = FALSE] + ad0
  derivative[one$ids, ] <- derivative[one$ids, , drop = FALSE] + ad1
  derivative[test, ] <- derivative[test, , drop = FALSE] + target$derivative
  out <- list(beta = target$beta, derivative = derivative)
  if (diagnostics) {
    # Isolated blocks for the independent stage-specific weighted-refit checks.
    out$direct <- pad(test, target$derivative)
    out$propensity <- pad(train, prop)
    out$censoring <- pad(train, cens)
    out$arm0 <- pad(zero$ids, ad0)
    out$arm1 <- pad(one$ids, ad1)
    out$a <- a
    out$nu <- nu
    out$e <- e
    out$p_nc <- p_nc
    out$eta0 <- zero$value
    out$eta1 <- one$value
  }
  out
}

mr_exp_dina_cox_derivative <- function(X, time, status, W, folds, native_beta) {
  if (length(folds$test) != 2L || any(!is.finite(time)) || !all(status %in% 0:1))
    stop("Cox discovery derivatives require two fixed folds, finite times and binary event status")
  parts <- lapply(seq_along(folds$test), function(k) {
    mr_exp_dina_cox_fold(X, time, status, W, folds$train[[k]], folds$test[[k]])
  })
  beta <- (parts[[1L]]$beta + parts[[2L]]$beta) / 2
  if (any(!is.finite(beta)) || max(abs(beta - native_beta)) > 1e-7)
    stop("Reconstructed Cox DINA coefficients disagree with the native fit")
  derivative <- (parts[[1L]]$derivative + parts[[2L]]$derivative) / 2
  if (any(!is.finite(derivative))) stop("Nonfinite Cox discovery derivative")
  derivative
}
