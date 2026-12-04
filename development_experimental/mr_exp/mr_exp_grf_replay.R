# Effect-ranked frontier identification. Both matrices have one row per
# candidate in the native enumeration order and one column per state.
mr_exp_grf_selector <- function(ledger, dmin.grf, effect_floor, log_scale = TRUE,
                                frontier_rule = "eff", effect_neighborhood = .10,
                                selection_rule = "neighborhood") {
  frontier_rule <- match.arg(frontier_rule, c("eff", "maxSG", "minSG", "effMaxSG", "effMinSG"))
  selection_rule <- match.arg(selection_rule, c("neighborhood", "pareto", "both"))
  stopifnot(is.data.frame(ledger), is.numeric(ledger$size), all(is.finite(ledger$size)),
            length(dmin.grf) == 1L, !is.na(dmin.grf),
            length(effect_floor) == 1L, !is.na(effect_floor),
            is.logical(log_scale), length(log_scale) == 1L, !is.na(log_scale),
            length(effect_neighborhood) == 1L, is.finite(effect_neighborhood),
            effect_neighborhood >= 0, effect_neighborhood < 1)
  pick <- getFromNamespace(".grf_frontier_select", "forestsearch")
  rows <- data.frame(index = seq_len(nrow(ledger)), size = ledger$size)
  clinical_floor <- if (log_scale) exp(effect_floor) else effect_floor

  rank_one <- function(effect, floor, discovery_stage = FALSE) {
    rows$effect <- effect
    winner <- pick(rows[is.finite(effect), , drop = FALSE], dmin = floor,
                   rule = frontier_rule, nbhd = effect_neighborhood, selection_rule = selection_rule)
    if (is.null(winner)) return(NA_integer_)
    if (!nrow(winner)) {
      # The native first-stage GRF caller expects a one-row selection after
      # the floor opens; a negative maximum can empty a relative-effect band.
      if (discovery_stage) stop("Native GRF discovery band is empty after admission")
      return(NA_integer_)
    }
    winner$index
  }

  function(clinical, discovery) {
    stopifnot(is.matrix(clinical), is.matrix(discovery),
              identical(dim(clinical), dim(discovery)), nrow(clinical) == nrow(rows))
    vapply(seq_len(ncol(clinical)), function(j) {
      dr_winner <- rank_one(discovery[, j], dmin.grf, discovery_stage = TRUE)
      if (is.na(dr_winner)) return(NA_integer_)
      beta <- clinical[, j]
      # Native .grf_reselect_on_effect retains the DR winner only when no
      # clinical coefficient can be scored. An empty clinical admission set
      # among finite coefficients instead yields no winner.
      if (!any(is.finite(beta))) return(dr_winner)
      rank_one(if (log_scale) exp(beta) else beta, clinical_floor)
    }, integer(1))
  }
}

# Local case-weight derivative of the actual native discovery mean in a
# balanced RCT with a single two-level baseline variable. On the forest's
# benefit-coded response U, Gamma0-Gamma1 = -4 (W-.5) (U-m_OOB); the fitted
# CATE cancels algebraically, including in positive-weight refits. A complete
# two-leaf outcome nuisance tree has exactly one feasible split here. Require
# this for every fitted tree; fixed seed fixes its honest subsample. In this
# regular neighborhood the OOB regression predictor is A(w*U)/(A w), where A
# is the *unit-weight* OOB leaf kernel. Differentiating uses all training
# subjects' effects on the OOB nuisance, not just the case's own DR value.
mr_exp_grf_balanced_contributions <- function(collected, candidates, scores, ids) {
  f <- collected$cs_forest
  x <- f$X.orig
  if (ncol(x) != 1L || length(unique(x[, 1L])) != 2L)
    stop("general OOB nuisance and split stability are unresolved for this baseline family")
  if (!all(f$W.hat == .5)) stop("the native known propensity must equal one half")
  # causal_forest() constructs its default Y.hat by this same regression fit.
  # Reconstruct once at the observation, never inside a multiplier bank.
  nuisance <- grf::regression_forest(x, f$Y.orig, num.trees = max(50L, f[["_num_trees"]]/4),
                                     ci.group.size = 1L, num.threads = f$num.threads,
                                     seed = f$seed)
  if (!all(lengths(nuisance[["_split_vars"]]) == 3L))
    stop("the two-level nuisance forest contains unsplit trees")
  # GRF serializes zero-based drawn and honest estimation row indices. With
  # just two covariate values, confirm an interior, genuinely improving split
  # on the splitting sample of every tree. Nonconstant competing partitions
  # cannot arise either at the root or after splitting a pure baseline level.
  u <- as.numeric(f$Y.orig)
  for (k in seq_along(nuisance[["_drawn_samples"]])) {
    estimation <- unlist(nuisance[["_leaf_samples"]][[k]], use.names = FALSE) + 1L
    growth <- setdiff(nuisance[["_drawn_samples"]][[k]] + 1L, estimation)
    by_level <- split(u[growth], x[growth, 1L])
    if (length(by_level) != 2L ||
        min(lengths(by_level)) <= ceiling(length(growth) * nuisance$tunable.params$alpha) ||
        abs(mean(by_level[[1]]) - mean(by_level[[2]])) <=
          sqrt(.Machine$double.eps) * max(1, abs(u[growth])))
      stop("the honest nuisance splitting sample has a tied or boundary split")
  }
  A <- grf::get_forest_weights(nuisance, num.threads = f$num.threads)
  atom <- as.numeric(x[,1] == min(x[,1]))
  if (any(!is.finite(A@x)) || any(A@x < 0) ||
      max(abs(Matrix::rowSums(A)-1)) > 1e-10 || max(abs(Matrix::diag(A))) > 1e-10 ||
      max(abs(as.numeric(A %*% atom)-atom)) > 1e-10)
    stop("OOB kernel must have unit row sums, zero diagonal and support within each baseline level")
  m <- as.numeric(f$Y.hat)
  arm_factor <- 4 * (f$W.orig - .5)
  gamma <- -arm_factor * (u-m)
  if (!isTRUE(all.equal(as.numeric(A %*% u), m, tolerance = 1e-10)) ||
      !isTRUE(all.equal(as.numeric(collected$dr_scores[,1]-collected$dr_scores[,2]),
                        gamma, tolerance = 1e-10)))
    stop("observed OOB nuisance or action-score reconstruction disagrees with the native fit")
  psi <- vapply(seq_along(candidates), function(j) {
    ix <- candidates[[j]]
    if (!setequal(ix, which(x[,1] == x[ix[1],1])))
      stop("candidate is not an entire fixed baseline level")
    size <- length(ix)
    observed <- mean(gamma[ix])
    if (!isTRUE(all.equal(observed, unname(scores[j]), tolerance = 1e-10)))
      stop("discovery score differs from the reconstructed native candidate mean")
    # For query i, dm_i/dw_k = A_ik * (U_k-m_i). Shift its influence back
    # to subject k, then add the derivative of the normalized empirical mean.
    weight <- numeric(length(ids))
    weight[ix] <- arm_factor[ix] / size
    d <- as.numeric(Matrix::crossprod(A, weight)) * u -
         as.numeric(Matrix::crossprod(A, weight * m))
    d[ix] <- d[ix] + (gamma[ix] - observed)/size
    d
  }, numeric(length(ids)))
  dimnames(psi) <- list(ids, names(scores))
  psi
}

# Collect the native depth-one/two frontier on complete observed trial rows.
# The collection-only floor is applied by native code AFTER fitting and
# building the baseline grid. It keeps the full table available even when the
# actual DR gate is closed. Only the replay selector uses the requested floors.
# effect_floor is the resolved clinical threshold on the coefficient scale.
mr_exp_grf_collect <- function(data, variables, spec, id.name, n.min,
                               maxdepth = 2L, dmin.grf = 0, effect_floor,
                               frontier_rule = "eff", effect_neighborhood = .10,
                               selection_rule = "neighborhood", is.RCT = TRUE,
                               frac.tau = .8, seed = 8316951L) {
  native <- asNamespace("forestsearch")
  native$.fs_preserve_rng()
  stopifnot(is.data.frame(data), length(variables) > 0L, !anyDuplicated(variables),
            length(id.name) == 1L, id.name %in% names(data),
            length(maxdepth) == 1L, maxdepth %in% 1:2,
            length(n.min) == 1L, is.finite(n.min), n.min == as.integer(n.min),
            n.min > 0L, length(dmin.grf) == 1L, !is.na(dmin.grf),
            length(effect_floor) == 1L, is.finite(effect_floor))
  survival <- identical(spec$outcome_type, "survival")
  binary <- identical(spec$outcome_type, "binary")
  continuous <- identical(spec$outcome_type, "continuous")
  if (!(survival && identical(spec$effect_measure, "HR") ||
        binary && spec$effect_measure %in% c("OR", "RR", "RD") ||
        continuous && identical(spec$effect_measure, "MD")))
    stop("The GRF collector supports survival HR, binary OR/RR/RD and continuous MD")
  if (!survival && (!is.logical(spec$adverse_outcome) ||
                    length(spec$adverse_outcome) != 1L || is.na(spec$adverse_outcome)))
    stop("Specify adverse_outcome explicitly for GLM discovery and reporting")
  required <- c(id.name, variables, spec$treat.name, spec$outcome.name, spec$event.name,
                spec$adjust_covariates, spec$offset.name)
  stopifnot(all(required %in% names(data)), all(complete.cases(data[, required, drop = FALSE])))
  subject_id <- as.character(data[[id.name]])
  stopifnot(!anyNA(subject_id), !anyDuplicated(subject_id), all(nzchar(subject_id)),
            all(data[[spec$treat.name]] %in% 0:1))
  if (survival) {
    event <- data[[spec$event.name]]
    treatment <- data[[spec$treat.name]]
    if (!all(event %in% 0:1) || !native$validate_grf_data(treatment, event, n.min) ||
        !all(0:1 %in% treatment[event == 1L]))
      stop("Native survival forest requires valid observed arms and events for an RMST horizon")
  }
  args <- list(data = data, confounders.name = variables, outcome.name = spec$outcome.name,
               treat.name = spec$treat.name, id.name = id.name, n.min = n.min,
               dmin.grf = -Inf, maxdepth = maxdepth, RCT = is.RCT, seedit = seed,
               return_selected_cuts_only = TRUE, grf_selection = "frontier", frontier_rule = "eff")
  if (survival) {
    args$event.name <- spec$event.name
    args$frac.tau <- frac.tau
    collected <- do.call(native$grf.subg.harm.survival, args)
  } else {
    args$outcome_type <- spec$outcome_type
    args$adverse_outcome <- spec$adverse_outcome
    collected <- do.call(native$grf.subg.harm.glm, args)
  }
  # Express the sign on the ORIGINAL outcome, including policytree's native
  # (-score,+score) survival encoding, which doubles the RMST difference.
  orientation <- if (survival) "2 * (control RMST - treated RMST)" else if (spec$adverse_outcome)
    "treated - control" else "control - treated"
  provenance <- list(variables = variables, spec = spec, n.min = n.min, maxdepth = maxdepth,
    dmin.grf = dmin.grf, effect_floor = effect_floor, frontier_rule = frontier_rule,
    selection_rule = selection_rule, effect_neighborhood = effect_neighborhood,
    is.RCT = is.RCT, seed = seed, frac.tau = if (survival) frac.tau,
    horizon = if (survival) collected$tau.rmst, discovery_orientation = orientation,
    discovery_scale = if (survival) "twice the RMST difference" else if (binary)
      "risk difference" else "mean difference", subject_id = subject_id)
  ledger <- collected$candidates
  if (is.null(ledger) || !nrow(ledger)) {
    if (length(collected$sg_def$conjunctions))
      stop("Native GRF selected a rule but returned no candidate table")
    return(list(status = "no_baseline_candidates", winner = NA_integer_, candidates = list(),
                subject_id = subject_id, ledger = data.frame(), contribution_status = "unavailable",
                provenance = provenance))
  }
  if (any(!is.finite(ledger$effect))) stop("Nonfinite native GRF discovery scores")
  keys <- paste0("grf", seq_len(nrow(ledger)))
  candidates <- setNames(lapply(seq_len(nrow(ledger)), function(i) {
    rule <- native$.grf_sg_def_from_candidate(ledger[i, , drop = FALSE])
    which(native$.grf_evaluate_subgroup(rule, data) == 0L)
  }), keys)
  stopifnot(all(lengths(candidates) == ledger$size))
  fit <- mr_exp_learner_fit(data, candidates, spec, subject_id)
  ledger$key <- keys
  ledger$clinical_effect <- fit$rank_beta
  scores <- setNames(ledger$effect, keys)
  selector <- mr_exp_grf_selector(ledger, dmin.grf, effect_floor, fit$log_scale,
                                  frontier_rule, effect_neighborhood, selection_rule)
  winner <- selector(matrix(fit$rank_beta, ncol = 1L), matrix(scores, ncol = 1L))
  psi <- NULL
  if (survival) {
    reason <- paste("Unavailable: fixed-horizon censoring-adjusted score and the",
                    "adaptive extremal RMST horizon require a joint first-order expansion")
  } else if (!isTRUE(is.RCT)) {
    reason <- "Unavailable: estimated propensity and OOB nuisance remainder are unverified"
  } else {
    derivative <- tryCatch(mr_exp_grf_balanced_contributions(collected, candidates, scores,
                                                             subject_id), error = identity)
    if (inherits(derivative, "error")) {
      reason <- paste("Unavailable:", conditionMessage(derivative))
    } else {
      psi <- derivative
      reason <- "Available: balanced RCT, regular two-level fixed-baseline OOB case-weight derivative"
    }
  }
  list(status = if (is.na(winner)) "no_observed_winner" else "ok",
       winner = winner, fit = fit, subject_id = subject_id, selector = selector,
       candidates = candidates, ledger = ledger, discovery_value = scores,
       discovery = list(value = scores, Psi = psi), contribution_status = reason,
       provenance = provenance)
}
