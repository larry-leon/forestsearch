# Frozen observed rows, no population input. Full case-weight refits verify
# local discovery derivatives only; the operational multiplier banks refit nothing.
Sys.setenv("_R_CHECK_LIMIT_CORES_" = "TRUE", OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
pkgload::load_all(".", quiet = TRUE)
dev <- "development_experimental"
for (file in c("mr_exp_grf_replay", "mr_exp_learner_fit", "mr_exp_mr_calibration",
               "mr_exp_blocked_calibration", "mr_exp_forest_identifier"))
  source(file.path(dev, "mr_exp", paste0(file, ".R")))
native <- asNamespace("forestsearch")
d <- readRDS(file.path(dev, "cox_s4_maxeffcons_pilot_2026-12-03", "results", "trial_01.rds"))[1:188,]
d$log_time <- log(d$y_sim)
x <- native$.build_grf_X(d, "meno")
n <- nrow(x)
w <- d$treat_sim
seed <- 227L
directory <- file.path(dev, "joint_replay_2026-12-03", "results")
metrics <- orientations <- list()
set.seed(6091)
make_bank <- function(cols) matrix(rnorm(n*cols), nrow = n, dimnames = list(as.character(d$id), NULL))
obs <- make_bank(40L)
outer <- make_bank(48L)
inner <- make_bank(36L)
for (type in c("binary", "continuous", "survival")) {
  # Compare both flags. Survival GRF always uses RMST as a benefit.
  for (adverse in c(FALSE, TRUE)) {
    response <- switch(type, binary = "event_sim", continuous = "log_time", survival = "y_sim")
    spec <- list(outcome_type = type, effect_measure = switch(type, binary = "OR", continuous = "MD", survival = "HR"),
                 treat.name = "treat_sim", outcome.name = response, event.name = if (type == "survival") "event_sim",
                 adverse_outcome = adverse)
    collect <- function(variables, randomized = TRUE, fixture = d) {
      mr_exp_grf_collect(fixture, variables, spec, "id", n.min = 30L, maxdepth = 1L,
                         effect_floor = -1, seed = seed, is.RCT = randomized)
    }
    result <- collect("meno")
    if (type == "survival") {
      tau <- .8 * min(tapply(d$y_sim[d$event_sim == 1L], w[d$event_sim == 1L], max))
      forest <- native$fit_causal_forest(x, d$y_sim, w, d$event_sim, tau, TRUE, seed)
      individual <- -2 * grf::get_scores(forest)
      stopifnot(is.null(result$discovery$Psi), identical(tau, result$provenance$horizon))
      expected_sign <- "2 * (control RMST - treated RMST)"
    } else {
      # Fit from the original untransformed response to verify the reported
      # contrast sign on that scale. The positive response is never recoded here.
      raw_forest <- grf::causal_forest(x, d[[response]], w, W.hat = .5, num.threads = 1L, seed = seed)
      raw_actions <- policytree::double_robust_scores(raw_forest)
      individual <- (if (adverse) -1 else 1) * (raw_actions[,1] - raw_actions[,2])
      expected_sign <- if (adverse) "treated - control" else "control - treated"
      stopifnot(!is.null(result$discovery$Psi))
    }
    reconstructed <- vapply(result$candidates, function(ix) mean(individual[ix]), numeric(1))
    orient_err <- max(abs(reconstructed - result$discovery$value))
    stopifnot(result$provenance$discovery_orientation == expected_sign, orient_err < 1e-8)
    orientations[[length(orientations)+1L]] <- data.frame(type, adverse, orientation = expected_sign,
      scale = result$provenance$discovery_scale, max_raw_scale_error = orient_err,
      horizon = if (type == "survival") tau else NA_real_)
    if (type == "survival" || !adverse) next

    # For both types refit the outcome nuisance with every case reweighted
    # in turn. In addition, refit the entire native causal forest for a
    # simultaneous direction at both step sizes. Raw numeric weights enter all
    # stages, exactly as in grf, and normalize only the empirical subgroup mean.
    u <- if (type == "binary") 1-d[[response]] else -d[[response]]
    unit <- grf::regression_forest(x, u, num.trees = 500, ci.group.size = 1L,
                                    num.threads = 1L, seed = seed)
    kernel <- grf::get_forest_weights(unit, num.threads = 1L)
    max_nuisance_error <- 0
    get_candidate_means <- function(subject_weight, full = FALSE) {
      if (full) {
        f <- grf::causal_forest(x, u, w, W.hat = .5, sample.weights = subject_weight,
                                num.threads = 1L, seed = seed)
        actions <- policytree::double_robust_scores(f)
        signed <- actions[,1] - actions[,2]
        m <- as.numeric(f$Y.hat)
      } else {
        f <- grf::regression_forest(x, u, sample.weights = subject_weight,
                                    num.trees = 500, ci.group.size = 1L, num.threads = 1L, seed = seed)
        stopifnot(identical(f[["_child_nodes"]], unit[["_child_nodes"]]),
                  identical(f[["_drawn_samples"]], unit[["_drawn_samples"]]))
        m <- as.numeric(stats::predict(f)$predictions)
        signed <- -4 * (w-.5) * (u-m)
      }
      expected_nuisance <- as.numeric((kernel %*% (subject_weight*u)) / (kernel %*% subject_weight))
      max_nuisance_error <<- max(max_nuisance_error, abs(expected_nuisance - m))
      vapply(result$candidates, function(ix) weighted.mean(signed[ix], subject_weight[ix]), numeric(1))
    }
    refit_all <- function(i) {
      weights <- rep(1, n)
      h <- 1e-4
      weights[i] <- 1+h
      plus <- get_candidate_means(weights)
      weights[i] <- 1-h
      minus <- get_candidate_means(weights)
      (plus-minus)/(2*h)
    }
    derivative <- result$discovery$Psi
    fd <- t(vapply(seq_len(n), refit_all, numeric(length(result$candidates))))
    all_error <- max(abs(fd - derivative))
    v <- cos(seq_len(n))  # includes both strata, signs and treatments
    directional_error <- vapply(c(1e-3,1e-4), function(h)
      max(abs((get_candidate_means(1+h*v, TRUE)-get_candidate_means(1-h*v, TRUE))/(2*h) -
                as.numeric(crossprod(v, derivative)))), numeric(1))
    score <- -4*(w-.5)*(u-unit$predictions[,1])
    direct_only <- matrix(0, n, length(result$candidates))
    for (j in seq_along(result$candidates)) {
      ix <- result$candidates[[j]]
      direct_only[ix,j] <- (score[ix]-mean(score[ix]))/length(ix)
    }
    max_nuisance_term <- max(abs(direct_only-derivative))
    stopifnot(all_error < 1e-7, max(directional_error) < 1e-7, max_nuisance_error < 1e-10,
              max_nuisance_term > 1e-6, max(abs(colSums(derivative))) < 1e-10,
              identical(rownames(derivative),as.character(d$id)))
    run <- mr_exp_learner_replay(result, obs, outer, inner, keep_winners = TRUE)
    zero <- result$selector(matrix(result$fit$rank_beta,ncol=1L),matrix(result$discovery$value,ncol=1L))
    stopifnot(identical(zero,result$winner), identical(run$winner, result$winner))
    roots <- c(sum(is.finite(run$states$T_sub)), sum(is.finite(run$states$T_comp)))
    endpoint <- run$intervals$method %in% c("Nested MR calibrated IJ","Ordinary robust-SE MR")
    ordinary <- subset(run$availability, method == "Ordinary robust-SE MR")
    ordinary_roots <- setNames(ordinary$usable_roots, ordinary$target)
    stopifnot(all(roots > 1L), sum(endpoint) == 4L,
              all(ordinary_roots[c("selected", "complement")] > 1L),
              all(is.finite(as.matrix(run$intervals[endpoint,3:6]))))
    metrics[[type]] <- data.frame(type, n, candidates = length(result$candidates), checked_subjects = n,
      all_max_error = all_error, direction_h_001 = directional_error[1], direction_h_0001 = directional_error[2],
      weighted_OOB_max_error = max_nuisance_error, max_OOB_derivative_term = max_nuisance_term,
      winner = zero, obs_draws = ncol(obs), outer_draws = ncol(outer), inner_draws = ncol(inner),
      selected_IJ_roots = roots[1], complement_IJ_roots = roots[2],
      selected_ordinary_roots = unname(ordinary_roots["selected"]),
      complement_ordinary_roots = unname(ordinary_roots["complement"]),
      finite_calibrated_rows = sum(endpoint))
    # Preserve unsupported cases explicitly.
    stopifnot(is.null(collect(c("meno","grade"))$discovery$Psi),
              is.null(collect("meno", FALSE)$discovery$Psi))
    if (type == "binary") {
      tie <- collect("meno", fixture=d[1:180,])
      stopifnot(is.null(tie$discovery$Psi), grepl("boundary split",tie$contribution_status))
    }
  }
}
write.csv(do.call(rbind, orientations), file.path(directory, "grf_contribution_orientation.csv"), row.names=FALSE)
write.csv(do.call(rbind, metrics), file.path(directory, "grf_contribution_checks.csv"), row.names=FALSE)
print(do.call(rbind, orientations))
print(do.call(rbind, metrics))
