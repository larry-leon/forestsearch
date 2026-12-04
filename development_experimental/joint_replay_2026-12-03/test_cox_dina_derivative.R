# Numerical case-weight validation only. The weighted fits below are independent
# of the replay implementation and never enter an operational multiplier draw.
pkgload::load_all(".", quiet = TRUE)
dev <- "development_experimental"
study <- file.path(dev, "joint_replay_2026-12-03")
for (file in c("mr_exp_learner_fit", "mr_exp_dina_replay", "mr_exp_dina_cox_replay")) {
  source(file.path(dev, "mr_exp", paste0(file, ".R")))
}
native <- asNamespace("forestsearch")
raw <- readRDS(file.path(dev, "cox_s4_maxeffcons_pilot_2026-12-03", "results", "trial_01.rds"))
raw <- as.data.frame(raw[seq_len(180L), ])
vars <- c("x1", "x2")
spec <- list(outcome_type = "survival", effect_measure = "HR", outcome.name = "y_sim",
             treat.name = "treat_sim", event.name = "event_sim", adverse_outcome = TRUE)
controls <- list(max_depth = 2L, n_folds = 2L, select_statistic = "effect", seed = 87L,
                 cens_type = "unknown")
stages <- c("propensity", "censoring", "arm0", "arm1", "direct")

# Each named weight vector targets exactly one likelihood. Joint perturbations
# share one global subject-weight vector between all training/validation folds.
weighted_fold <- function(data, train, test, weights) {
  tr <- data[train, , drop = FALSE]
  te <- data[test, , drop = FALSE]
  design_train <- model.matrix(~ x1 + x2, tr)
  design_test <- model.matrix(~ x1 + x2, te)
  nuisance_probability <- function(response, case_weights) {
    fitted <- glm.fit(design_train, response, weights = case_weights[train],
                      family = quasibinomial("logit"))
    stopifnot(fitted$converged, !anyNA(fitted$coefficients))
    plogis(drop(design_test %*% fitted$coefficients))
  }
  e <- nuisance_probability(tr$treat_sim, weights$propensity)
  p_nc <- nuisance_probability(tr$event_sim, weights$censoring)
  e <- pmin(pmax(e, 1e-8), 1 - 1e-8)
  # The native unknown-censoring model uses one pooled status regression.
  # Its prediction enters both arms of the original quotient, including epsilon.
  a <- e*p_nc / (e*p_nc + (1-e)*p_nc + 1e-6)
  arm_lp <- function(arm, case_weights) {
    ix <- which(tr$treat_sim == arm)
    arm_data <- tr[ix, , drop = FALSE]
    arm_data$case_mass <- case_weights[train[ix]]
    fit <- survival::coxph(survival::Surv(y_sim, event_sim) ~ x1 + x2,
                           data = arm_data, weights = case_mass, ties = "efron",
                           robust = FALSE)
    # Keep the native predict.coxph reference, including the effect of weights
    # on the arm's centering for non-dummy covariates.
    as.numeric(stats::predict(fit, newdata = te, type = "lp"))
  }
  eta0 <- arm_lp(0, weights$arm0)
  eta1 <- arm_lp(1, weights$arm1)
  nu <- a*eta1 + (1-a)*eta0
  te$resW <- te$treat_sim - a
  te$int1 <- te$resW*te$x1
  te$int2 <- te$resW*te$x2
  te$nu <- nu
  te$case_mass <- weights$direct[test]
  target <- survival::coxph(survival::Surv(y_sim, event_sim) ~
                              resW + int1 + int2 + offset(nu) - 1,
                            data = te, weights = case_mass, ties = "efron",
                            robust = FALSE)
  stopifnot(all(is.finite(stats::coef(target))))
  list(beta = unname(stats::coef(target)), e = e, p_nc = p_nc, a = a,
       nu = nu, eta0 = eta0, eta1 = eta1)
}

check_fixture <- function(name) {
  d <- raw
  d$x1 <- as.integer(d$age >= 55)
  d$x2 <- as.integer(d$pgr >= 50)
  if (name == "grouped_times_grade") {
    # A computation fixture with tied event times and a centered arm covariate.
    # Retain the recorded status, treatment and all subject IDs.
    d$y_sim <- pmax(1, round(d$y_sim/4))
    d$x1 <- as.numeric(d$grade)
  }
  col <- mr_exp_dina_collect(d, vars, spec, "id", 25L, hr.threshold = 1, dina_args = controls)
  if (is.null(col$discovery$Psi)) stop(col$contribution_status)
  stopifnot(identical(rownames(col$discovery$Psi), as.character(d$id)),
            identical(colnames(col$discovery$Psi), names(col$fit$candidates)))
  n <- nrow(d)
  masses <- setNames(rep(list(rep(1, n)), length(stages)), stages)
  X <- as.matrix(d[, vars])
  Y <- data.frame(time = d$y_sim, status = d$event_sim)
  W <- d$treat_sim
  fold_ids <- seq_along(col$folds$test)
  fold_fit <- function(k, w) weighted_fold(d, col$folds$train[[k]], col$folds$test[[k]], w)
  analytic <- lapply(fold_ids, function(k) {
    mr_exp_dina_cox_fold(X, Y$time, Y$status, W, col$folds$train[[k]],
                         col$folds$test[[k]], diagnostics = TRUE)
  })
  native_errors <- list()
  for (k in fold_ids) {
    tr <- col$folds$train[[k]]
    te <- col$folds$test[[k]]
    trX <- X[tr, , drop = FALSE]
    teX <- X[te, , drop = FALSE]
    trY <- Y[tr, , drop = FALSE]
    teY <- Y[te, , drop = FALSE]
    # These native functions are references for unit weights only.
    propensity <- native$.dina_fit_propensity(trX, W[tr], "logistic")
    arms <- native$.dina_fit_baselines_cox(trX, trY, W[tr], "cox")
    censor <- native$.dina_fit_censoring_cox(trX, trY, W[tr], arms$eta0_train,
                                            arms$eta1_train, "unknown", list(), 500L)
    nuisance <- native$.dina_combine_nuisance_cox(propensity, arms$eta0_fn, arms$eta1_fn,
                                                  censor$censor0_fn, censor$censor1_fn, 1e-6)
    held <- nuisance(teX)
    native_fold <- c(list(beta = native$.dina_step2_cox(teX, teY, W[te], nuisance)$beta,
                          e = propensity(teX), p_nc = censor$censor0_fn(teX, NULL),
                          eta0 = arms$eta0_fn(teX), eta1 = arms$eta1_fn(teX)), held)
    unweighted <- fold_fit(k, masses)
    for (field in names(native_fold)) {
      error <- max(abs(unweighted[[field]] - native_fold[[field]]))
      analytic_error <- max(abs(analytic[[k]][[field]] - native_fold[[field]]))
      stopifnot(is.finite(error), is.finite(analytic_error),
                error < 1e-8, analytic_error < 1e-8)
      native_errors[[length(native_errors) + 1L]] <- data.frame(
        fixture = name, fold = k, quantity = field, max_abs_refit_error = error,
        max_abs_analytic_baseline_error = analytic_error)
    }
  }
  evaluate <- function(weights) {
    colMeans(do.call(rbind, lapply(fold_ids, function(k) fold_fit(k, weights)$beta)))
  }
  unit_beta <- evaluate(masses)
  stopifnot(max(abs(unit_beta - coef(col$learner))) < 1e-8)
  loadings <- vapply(col$fit$candidates, function(ix) c(1, colMeans(X[ix, , drop = FALSE])),
                     numeric(1L + ncol(X)))
  stopifnot(max(abs(col$discovery$value - col$orientation*drop(unit_beta %*% loadings))) < 1e-8)
  analytic_beta <- Reduce("+", lapply(analytic, "[[", "derivative")) / length(fold_ids)
  stopifnot(max(abs(col$orientation*analytic_beta %*% loadings - col$discovery$Psi)) < 1e-10)
  # Full subject-by-candidate matrix at h=1e-3; repeat every direction at
  # h=2.5e-4 to distinguish truncation from convergence/roundoff error.
  steps <- c(1e-3, 2.5e-4)
  summary <- lapply(steps, function(h) {
    numerical_beta <- t(vapply(seq_len(n), function(i) {
      signed_fit <- function(sign) {
        wt <- rep(1, n)
        wt[i] <- wt[i] + sign*h
        evaluate(setNames(rep(list(wt), length(stages)), stages))
      }
      (signed_fit(1) - signed_fit(-1)) / (2*h)
    }, numeric(length(unit_beta))))
    numerical <- col$orientation * numerical_beta %*% loadings
    error <- abs(numerical - col$discovery$Psi)
    stopifnot(max(error) < 1e-6, max(abs(numerical_beta - analytic_beta)) < 1e-6,
              max(abs(colSums(col$discovery$Psi))) < 1e-7)
    data.frame(fixture = name, n = n, folds = length(fold_ids),
               candidates = ncol(loadings), h = h,
               tied_death_times = sum(table(Y$time[Y$status == 1]) > 1L),
               max_abs_candidate_error = max(error), rms_candidate_error = sqrt(mean(error^2)),
               max_abs_beta_error = max(abs(numerical_beta - analytic_beta)),
               max_abs_contribution = max(abs(col$discovery$Psi)),
               max_abs_column_sum = max(abs(colSums(col$discovery$Psi))))
  })
  # Isolate every fitting stage in each fold. A dense direction exercises all
  # subjects; a larger step and tighter absolute tolerance resolve the small
  # unknown-censoring term that survives the native 1e-6 denominator constant.
  direction <- sin(seq_len(n)*1.37) + cos(seq_len(n)*0.43)/2
  stage_errors <- list()
  for (k in fold_ids) for (stage in stages) {
    h <- if (stage == "censoring") .005 else .0005
    upper <- lower <- masses
    upper[[stage]] <- 1 + h*direction
    lower[[stage]] <- 1 - h*direction
    fd <- (fold_fit(k, upper)$beta - fold_fit(k, lower)$beta) / (2*h)
    predicted <- drop(crossprod(direction, analytic[[k]][[stage]]))
    error <- max(abs(fd - predicted))
    magnitude <- max(abs(predicted))
    tolerance <- if (stage == "censoring") 1e-10 + .005*magnitude else 1e-6
    stopifnot(length(predicted) == length(fd), is.finite(error), magnitude > 0,
              error < tolerance)
    stage_errors[[length(stage_errors)+1L]] <- data.frame(fixture = name, fold = k,
      stage = stage, h = h, max_abs_analytic = magnitude, max_abs_error = error,
      tolerance = tolerance)
  }
  list(summary = do.call(rbind, summary), native = do.call(rbind, native_errors),
       stage = do.call(rbind, stage_errors))
}

checks <- lapply(c("original_times_indicators", "grouped_times_grade"), check_fixture)
for (record in names(checks[[1L]])) {
  values <- do.call(rbind, lapply(checks, "[[", record))
  write.csv(values, file.path(study, "results", paste0("cox_dina_derivative_", record, ".csv")),
            row.names = FALSE)
  print(values, digits = 4, row.names = FALSE)
}
