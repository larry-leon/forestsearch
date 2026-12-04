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
  ledger <- collected$candidates
  if (is.null(ledger) || !nrow(ledger)) {
    if (length(collected$sg_def$conjunctions))
      stop("Native GRF selected a rule but returned no candidate table")
    return(list(status = "no_baseline_candidates", winner = NA_integer_, candidates = list(),
                subject_id = subject_id, ledger = data.frame(), contribution_status = "unavailable"))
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
  # Scores are fitted candidate averages, not influence columns. Out-of-bag
  # nuisance fitting and (for survival) censoring and the fitted RMST horizon
  # enter their sampling law. No candidate-score IF is asserted here.
  list(status = if (is.na(winner)) "no_observed_winner" else "ok",
       winner = winner, fit = fit, subject_id = subject_id, selector = selector,
       candidates = candidates, ledger = ledger, discovery_value = scores,
       discovery = list(value = scores, Psi = NULL),
       contribution_status = if (survival)
         "Unavailable: out-of-bag survival nuisance, censoring and data-dependent RMST horizon"
       else "Unavailable: joint derivative of the fitted out-of-bag nuisance and DR candidate means",
       provenance = list(variables = variables, spec = spec, n.min = n.min, maxdepth = maxdepth,
         dmin.grf = dmin.grf, effect_floor = effect_floor, frontier_rule = frontier_rule,
         selection_rule = selection_rule, effect_neighborhood = effect_neighborhood,
         is.RCT = is.RCT, seed = seed, frac.tau = if (survival) frac.tau,
         horizon = if (survival) collected$tau.rmst, discovery_orientation = "control - treated",
         subject_id = subject_id))
}
