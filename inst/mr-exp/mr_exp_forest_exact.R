# Exact forest-search replay for mr_exp_forestsearch_ci(subgroup_method =
# "consistency", sg_focus = "maxeffCons").
#
# The native search runs unchanged with mr_inference = FALSE. Its candidate
# family and its selection rule are then taken from the native search itself:
#
# * Family: every enumerated combination is evaluated by the native
#   get_covs_in() and evaluate_combination_with_status() on the inputs the
#   native call to search_combinations_parallel() received, with only
#   disable_effect_floor = TRUE. The status-7 combinations, in enumeration
#   order, form the family; the native m1.threshold filter is applied to it.
# * Rule: at every coefficient state the native steps are applied in the
#   native order -- the strict effect screen, the has_subgroups gate, the
#   inclusive consistency-stage re-filter, near-duplicate removal in the
#   native row order, the N.x < 10 rule, the rounded closed-form consistency
#   rule, and the maxeffCons sort with its ties -- with hazard ratios and their
#   limits moved by exp(b - b_observed) and standard errors held at their
#   observed values.
# * Binary outcomes (OR, RR, RD; task TASK_forestsearch_binary_exact_route_v01):
#   the native search table is on the working coefficient scale (log-OR,
#   log-RR, RD), so the effect and its limits move by + (b - b_observed), and
#   the gate and the consistency rule use the native comparison-scale
#   consistency threshold. The survival arithmetic is unchanged.
#
# Settings the replay cannot reproduce are refused by name. A disagreement
# between the replay and the native search is an error of class
# "mr_exp_forest_mismatch", never an unavailable row.

mr_exp_forest_condition <- function(class, ...) {
  stop(errorCondition(paste0(...), class = c(class, "mr_exp_forest_error"), call = NULL))
}
mr_exp_forest_refuse <- function(...) mr_exp_forest_condition("mr_exp_forest_refusal", ...)
mr_exp_forest_mismatch <- function(...) mr_exp_forest_condition("mr_exp_forest_mismatch", ...)

# ---------------------------------------------------------------------------
# Settings (task section 2b). Arguments as supplied; received values are
# checked again after the native run.
# ---------------------------------------------------------------------------
mr_exp_exact_check_args <- function(args, mr_inference_args) {
  ns <- asNamespace("forestsearch")
  refuse <- mr_exp_forest_refuse
  focus <- tryCatch(ns$.normalize_sg_focus(args$sg_focus), error = function(e) NA)
  if (!identical(focus, "maxeffCons"))
    refuse("sg_focus: the forest-search route supports sg_focus = \"maxeffCons\" only.")
  pick <- function(x, choices) tryCatch(match.arg(x, choices), error = function(e) NA_character_)
  if (!is.null(args$consistency_method) &&
      !identical(pick(args$consistency_method, c("resample", "split")), "resample"))
    refuse("consistency_method: the forest-search route supports consistency_method = \"resample\" only.")
  outcome <- if (is.null(args$outcome_type)) "survival" else
    pick(args$outcome_type, c("survival", "binary", "continuous", "count"))
  if (!isTRUE(outcome %in% c("survival", "binary")))
    refuse("outcome_type: the forest-search route supports survival outcomes (Cox hazard ratio) ",
           "and binary outcomes (effect_measure = \"OR\", \"RR\" or \"RD\") only.")
  if (identical(outcome, "survival") && !is.null(args$effect_measure) &&
      !identical(args$effect_measure, "HR"))
    refuse("effect_measure: the forest-search route supports the Cox hazard ratio (effect_measure = \"HR\") only.")
  if (identical(outcome, "binary") && !is.null(args$effect_measure) &&
      !(length(args$effect_measure) == 1L && isTRUE(args$effect_measure %in% c("OR", "RR", "RD"))))
    refuse("effect_measure: for binary outcomes the forest-search route supports ",
           "effect_measure = \"OR\", \"RR\" or \"RD\" only.")
  for (flag in c("use_lasso", "use_grf", "use_dina")) {
    if (!is.null(args[[flag]]) && !identical(args[[flag]], FALSE))
      refuse(flag, ": candidates supplied by LASSO, GRF or DINA inside the forest search do not ",
             "form a fixed family; the forest-search route requires ", flag, " = FALSE.")
  }
  for (input in c("grf_res", "grf_cuts", "dina_res", "dina_cuts")) {
    if (!is.null(args[[input]]))
      refuse(input, ": cuts from a GRF or DINA fit are not supported; candidates must come ",
             "from the covariates alone.")
  }
  if (!is.null(args$max_subgroups_search) &&
      !identical(as.numeric(args$max_subgroups_search), Inf))
    refuse("max_subgroups_search: the forest-search route requires max_subgroups_search = Inf.")
  if (!("stop_threshold" %in% names(args)) || !is.null(args$stop_threshold))
    refuse("stop_threshold: pass stop_threshold = NULL. forestsearch() defaults stop_threshold ",
           "to pconsistency.threshold, and early stopping is not part of the replayed rule.")
  if (!is.null(args$adjust_covariates))
    refuse("adjust_covariates: the forest-search route requires adjust_covariates = NULL.")
  if (!is.null(args$mr_inference) && !identical(args$mr_inference, FALSE))
    refuse("mr_inference: the forest-search route runs the native search with mr_inference = FALSE ",
           "and computes every interval from its exact replay family; omit mr_inference.")
  allowed <- c("multiplier", "draws", "seed", "include_complement")
  unknown <- setdiff(names(mr_inference_args), allowed)
  if (length(unknown))
    refuse("mr_inference_args: ", paste(unknown, collapse = ", "), " not supported on the ",
           "forest-search route, which implements Gaussian multipliers, the observed draw count, ",
           "the seed and include_complement = TRUE only.")
  if (!is.null(mr_inference_args$multiplier) && !identical(mr_inference_args$multiplier, "gaussian"))
    refuse("mr_inference_args$multiplier: the forest-search route requires multiplier = \"gaussian\".")
  if (!is.null(mr_inference_args$include_complement) &&
      !identical(mr_inference_args$include_complement, TRUE))
    refuse("mr_inference_args$include_complement: the forest-search route requires include_complement = TRUE.")
  seed <- mr_inference_args$seed
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
                         seed != floor(seed) || abs(seed) > .Machine$integer.max))
    refuse("mr_inference_args$seed: must be a finite integer.")
  invisible(TRUE)
}

# ---------------------------------------------------------------------------
# Scoped copies of the native search. forestsearch() and subgroup.search()
# run with their own bodies in a per-call scope whose parent is the package
# namespace. search_combinations_parallel() and subgroup.consistency() are
# reached through recorders with the native formals that store the received
# arguments and call the native functions. Nothing in the namespace changes.
# ---------------------------------------------------------------------------
mr_exp_exact_runtime <- function() {
  ns <- asNamespace("forestsearch")
  scope <- new.env(parent = ns)
  saved <- new.env(parent = emptyenv())
  recorder <- function(name) {
    native <- get(name, envir = ns, inherits = FALSE)
    f <- native
    body(f) <- quote({
      .args <- list()
      for (.nm in names(formals(.native))) {
        if (!eval(call("missing", as.name(.nm)))) .args[.nm] <- list(get(.nm, inherits = FALSE))
      }
      .received <- .args
      .defaults <- formals(.native)
      .frame <- list2env(.args, parent = asNamespace("forestsearch"))
      for (.nm in setdiff(names(.defaults), names(.args))) {
        if (!identical(.defaults[[.nm]], quote(expr = )))
          .received[.nm] <- list(eval(.defaults[[.nm]], .frame))
      }
      .saved[[.name]] <- .received
      do.call(.native, .args)
    })
    environment(f) <- list2env(list(.native = native, .saved = saved, .name = name), parent = ns)
    f
  }
  local_native <- function(name) {
    fun <- get(name, envir = ns, inherits = FALSE)
    environment(fun) <- scope
    fun
  }
  scope$subgroup.search <- local_native("subgroup.search")
  scope$search_combinations_parallel <- recorder("search_combinations_parallel")
  scope$subgroup.consistency <- recorder("subgroup.consistency")
  list(search = local_native("forestsearch"), saved = saved)
}

# ---------------------------------------------------------------------------
# Family: every enumerated combination, native evaluation, effect floor off.
# ---------------------------------------------------------------------------
mr_exp_exact_enumerate <- function(a) {
  ns <- asNamespace("forestsearch")
  ci <- a$combo_info
  zc <- colnames(a$zz)
  evaluate <- function(covs, kk, floor_off) ns$evaluate_combination_with_status(
    covs.in = covs, yy = a$yy, dd = a$dd, tt = a$tt, zz = a$zz,
    n.min = a$n.min, d0.min = a$d0.min, d1.min = a$d1.min,
    hr.threshold = a$hr.threshold, minp = a$minp, rmin = a$rmin, kk = kk,
    estimator_fn = a$estimator_fn, df_clean = a$df_clean,
    outcome_type = a$outcome_type, adjust_covariates = a$adjust_covariates,
    disable_effect_floor = floor_off)
  count <- ci$max_count
  status <- status_native <- K <- n_mem <- rep(NA_integer_, count)
  label <- character(count)
  result <- vector("list", count)
  members <- vector("list", count)
  for (kk in seq_len(count)) {
    covs <- ns$get_covs_in(kk, a$maxk, a$L, ci$counts_1, ci$indices_1,
                           ci$counts_2, ci$indices_2, ci$counts_3, ci$indices_3)
    K[kk] <- as.integer(sum(covs))
    label[kk] <- paste(zc[covs == 1], collapse = " & ")
    mem <- which(ns$get_subgroup_membership(a$zz, covs) == 1)
    n_mem[kk] <- length(mem)
    if (K[kk] > a$maxk) next
    r <- evaluate(covs, kk, TRUE)
    status[kk] <- as.integer(r$status)
    status_native[kk] <- status[kk]
    if (identical(status[kk], 7L)) {
      result[[kk]] <- as.numeric(r$result)
      members[[kk]] <- mem
      if (!(result[[kk]][8] > a$hr.threshold)) status_native[kk] <- 6L
    } else if (identical(status[kk], 5L)) {
      # A fit that passes Cox but fails survfit is status 5 with the floor
      # off and status 6 natively when its HR is at or below the floor.
      status_native[kk] <- as.integer(evaluate(covs, kk, FALSE)$status)
    }
  }
  list(table = data.frame(kk = seq_len(count), K = K, label = label, n_mem = n_mem,
                          status_floor_off = status, status_native = status_native,
                          stringsAsFactors = FALSE),
       result = result, members = members)
}

# ---------------------------------------------------------------------------
# Replay rule. `P` holds only fixed per-candidate vectors and settings, so the
# selector built from it travels to workers without the data or the fit.
# ---------------------------------------------------------------------------
mr_exp_exact_params <- function(tab, beta_obs, se, settings) {
  ns <- asNamespace("forestsearch")
  G <- nrow(tab)
  tol <- 0.001
  fixed <- vapply(c("K", "n", "E", "d1", "m1", "m0"), function(v) {
    x <- round(as.numeric(tab[[v]]) / tol)
    ifelse(is.na(x), "NA", format(x, scientific = FALSE, trim = TRUE))
  }, character(G))
  if (G == 1L) fixed <- matrix(fixed, nrow = 1L)
  key <- apply(fixed, 1L, paste, collapse = "_")
  groups <- split(seq_len(G), key)
  groups <- groups[lengths(groups) > 1L]
  pairs <- do.call(rbind, lapply(groups, function(g) t(utils::combn(g, 2L))))
  if (is.null(pairs)) pairs <- matrix(integer(), 0L, 2L)
  pthr <- settings$pconsistency.threshold
  digits <- settings$pconsistency.digits
  # Survival: log(hr.consistency). Binary: the native comparison-scale
  # consistency threshold (log for OR/RR, identity for RD).
  log_hcons <- if (is.null(settings$comparison_threshold)) log(settings$hr.consistency) else
    settings$comparison_threshold
  literal <- function(b, g) round(pmax(0, 2 * stats::pnorm((b - log_hcons) / se[g]) - 1), digits) >= pthr
  mode <- if (pthr <= 0) "all" else if (pthr > 1) "none" else "threshold"
  cut <- band <- rep(NA_real_, G)
  if (identical(mode, "threshold")) {
    p_eff <- ns$.fs_pcons_eff(pthr, digits)
    cut <- log_hcons + stats::qnorm((1 + p_eff) / 2) * se
    band <- 1e-9 * (1 + abs(cut))
    g <- seq_len(G)
    if (!all(literal(cut + 4 * band, g)) || any(literal(cut - 4 * band, g)))
      mr_exp_forest_mismatch("The threshold form of the rounded consistency rule does not bracket ",
                             "the literal rule for every candidate.")
  }
  list(G = G, kk = as.integer(tab$kk), K = as.numeric(tab$K), n = as.numeric(tab$n),
       E = as.numeric(tab$E), d1 = as.numeric(tab$d1), m1 = as.numeric(tab$m1),
       m0 = as.numeric(tab$m0), hr = as.numeric(tab$HR), lo = as.numeric(tab$L),
       uo = as.numeric(tab$U), beta_obs = as.numeric(beta_obs), se = as.numeric(se),
       hr_threshold = settings$hr.threshold,
       hr_threshold_consistency = settings$hr.threshold.consistency,
       gate_threshold = settings$gate_threshold,
       hr_consistency = settings$hr.consistency, log_hcons = log_hcons,
       pthr = pthr, digits = digits, cons_mode = mode, cons_cut = cut, cons_band = band,
       nmask = as.numeric(tab$n) >= 10, pair_i = as.integer(pairs[, 1L]),
       pair_j = as.integer(pairs[, 2L]), tol = tol, tie_band = 1e-12,
       additive = isTRUE(settings$additive))
}

# The vectorized rule. `beta` is G x S; returns the winner per column, or NA.
mr_exp_exact_rule <- function(beta, P, detail = FALSE) {
  beta <- as.matrix(beta)
  G <- P$G
  if (nrow(beta) != G) stop("The forest replay selector expects ", G, " rows", call. = FALSE)
  if (is.integer(beta)) storage.mode(beta) <- "double"
  S <- ncol(beta)
  ok <- is.finite(beta)
  D <- beta - P$beta_obs
  # Survival: hazard ratios move by exp(D). Binary: the table is on the
  # working coefficient scale and moves by + D.
  additive <- isTRUE(P$additive)
  HR <- if (additive) P$hr + D else P$hr * exp(D)
  # 1. Search effect screen, strict.
  # A non-finite coefficient is never admitted. Every later mask is a
  # conjunction with `screen`, so FALSE & NA leaves no missing value.
  screen <- HR > P$hr_threshold
  if (!all(ok)) screen[!ok] <- FALSE
  # 2. has_subgroups gate over the screen survivors.
  gate <- colSums(screen & HR > P$gate_threshold) > 0L
  # 3. Consistency-stage re-filter, inclusive (m1.threshold is fixed and was
  #    applied to the family).
  pool <- screen & HR >= P$hr_threshold_consistency
  pool[, !gate] <- FALSE
  # 4. Near-duplicate removal: the key is K, n, E, d1, m1, m0, HR, L(HR),
  #    U(HR) rounded to the tolerance; in the native order (-HR, K, enumeration)
  #    the first of each key is kept. Candidates can share a key only when
  #    their fixed columns agree, so only those pairs are examined.
  removed <- matrix(FALSE, G, S)
  if (length(P$pair_i)) {
    pi <- P$pair_i
    pj <- P$pair_j
    both <- pool[pi, , drop = FALSE] & pool[pj, , drop = FALSE]
    if (any(both)) {
      key_equal <- function(x, y) {
        x <- round(x / P$tol)
        y <- round(y / P$tol)
        e <- x == y
        e[is.na(e)] <- is.na(x[is.na(e)]) & is.na(y[is.na(e)])
        e
      }
      hi <- HR[pi, , drop = FALSE]
      hj <- HR[pj, , drop = FALSE]
      if (additive) {
        di <- D[pi, , drop = FALSE]
        dj <- D[pj, , drop = FALSE]
        same <- both & key_equal(hi, hj) & key_equal(P$lo[pi] + di, P$lo[pj] + dj) &
          key_equal(P$uo[pi] + di, P$uo[pj] + dj)
      } else {
        ei <- exp(D[pi, , drop = FALSE])
        ej <- exp(D[pj, , drop = FALSE])
        same <- both & key_equal(hi, hj) & key_equal(P$lo[pi] * ei, P$lo[pj] * ej) &
          key_equal(P$uo[pi] * ei, P$uo[pj] * ej)
      }
      hit <- which(same, arr.ind = TRUE)
      if (nrow(hit)) {
        # In the order (-HR, K, enumeration) with K equal and i < j, i comes
        # first unless its hazard ratio is strictly smaller.
        i_first <- hi[hit] >= hj[hit]
        removed[cbind(ifelse(i_first, pj[hit[, 1L]], pi[hit[, 1L]]), hit[, 2L])] <- TRUE
      }
    }
  }
  # 5. N.x < 10 and the rounded closed-form consistency rule, standard errors
  #    held at their observed values.
  cons <- switch(P$cons_mode,
    all = matrix(TRUE, G, S),
    none = matrix(FALSE, G, S),
    {
      cons <- beta >= P$cons_cut
      amb <- ok & abs(beta - P$cons_cut) <= P$cons_band
      if (any(amb)) {
        idx <- which(amb)
        g <- (idx - 1L) %% G + 1L
        cons[idx] <- round(pmax(0, 2 * stats::pnorm((beta[idx] - P$log_hcons) / P$se[g]) - 1),
                           P$digits) >= P$pthr
      }
      cons
    })
  admitted <- pool & !removed & cons & P$nmask
  # 6. maxeffCons: sort_subgroups() orders the passers by (-hr, K) after the
  #    hazard ratio passed through the character row (15 significant digits);
  #    remaining ties keep the preview order (-HR, K, enumeration).
  M <- HR
  M[!admitted] <- -Inf
  winner <- max.col(t(M), ties.method = "first")
  top <- M[cbind(winner, seq_len(S))]
  winner[!(top > -Inf)] <- NA_integer_
  band <- admitted & sweep(M, 2L, top * (1 - P$tie_band), ">=")
  for (s in which(!is.na(winner) & colSums(band) > 1L)) {
    g <- which(band[, s])
    hs <- HR[g, s]
    winner[s] <- if (all(hs == hs[1L])) g[order(P$K[g], g)][1L] else
      g[order(-as.numeric(as.character(hs)), P$K[g], -hs, g)][1L]
  }
  winner <- as.integer(winner)
  if (!detail) return(winner)
  list(winner = winner, screen = screen, gate = gate, pool = pool, removed = removed,
       consistency = cons, admitted = admitted)
}

mr_exp_exact_selector <- function(P) {
  rule <- mr_exp_exact_rule
  environment(rule) <- baseenv()
  select <- function(beta) rule(beta, P)
  environment(select) <- list2env(list(rule = rule, P = P), parent = baseenv())
  select
}

# The literal pipeline at one state: the perturbed search table passed through
# the native functions themselves, in the native order.
mr_exp_exact_literal <- function(P, b, m1_threshold = Inf) {
  ns <- asNamespace("forestsearch")
  d <- b - P$beta_obs
  move <- if (isTRUE(P$additive)) function(x) x + d else function(x) x * exp(d)
  tab <- data.table::data.table(grp = as.numeric(P$kk), K = P$K, n = P$n, E = P$E, d1 = P$d1,
                                m1 = P$m1, m0 = P$m0, HR = move(P$hr),
                                `L(HR)` = move(P$lo), `U(HR)` = move(P$uo))
  tab <- tab[is.finite(b)]
  # Search: effect screen, then format_search_results() order.
  hs <- tab[tab$HR > P$hr_threshold]
  if (!nrow(hs)) return(NA_integer_)
  hs <- data.table::setorder(hs, -HR, K)
  if (!any(hs$HR > P$gate_threshold, na.rm = TRUE)) return(NA_integer_)
  # Consistency stage.
  if (is.finite(m1_threshold)) {
    hs <- hs[!is.na(hs$m1)]
    found <- hs[hs$HR >= P$hr_threshold_consistency & hs$m1 <= m1_threshold]
  } else {
    found <- hs[hs$HR >= P$hr_threshold_consistency]
  }
  if (!nrow(found)) return(NA_integer_)
  if (nrow(found) > 1L) found <- ns$remove_near_duplicate_subgroups(found)
  found <- ns$sort_subgroups_preview(found, "maxeffCons")
  rows <- list()
  for (m in seq_len(nrow(found))) {
    if (found$n[m] < 10) next
    g <- match(found$grp[m], P$kk)
    pc <- round(max(0, 2 * stats::pnorm((b[g] - P$log_hcons) / P$se[g]) - 1), P$digits)
    if (isTRUE(pc < P$pthr)) next
    row <- c(pc, found$HR[m], found$n[m], found$E[m], found$grp[m], m, found$K[m], "")
    names(row) <- c("Pcons", "hr", "N", "E", "g", "m", "K", "M.1")
    rows[[length(rows) + 1L]] <- row
  }
  if (!length(rows)) return(NA_integer_)
  res <- data.table::as.data.table(do.call(rbind, rows))
  cols <- c("Pcons", "hr", "N", "E", "K", "g")
  res[, (cols) := lapply(.SD, as.numeric), .SDcols = cols]
  res <- ns$sort_subgroups(res, sg_focus = "maxeffCons")
  match(res$g[1L], P$kk)
}

# ---------------------------------------------------------------------------
# The forest-search route.
# ---------------------------------------------------------------------------
mr_exp_exact_observed_bank <- function(n, draws, seed, ids) {
  ns <- asNamespace("forestsearch")
  ns$.fs_preserve_rng()
  # The released MR option: set.seed(seed) at the entry of fs_mr_inference(),
  # then .fs_mr_multipliers(n, draws, "gaussian") under the caller's generator.
  set.seed(seed)
  bank <- ns$.fs_mr_multipliers(n, draws, "gaussian")
  dimnames(bank) <- list(ids, NULL)
  bank
}

mr_exp_exact_forest_ci <- function(df.analysis, args, mr_inference_args, calibration,
                                   parallel_args) {
  ns <- asNamespace("forestsearch")
  mismatch <- mr_exp_forest_mismatch
  refuse <- mr_exp_forest_refuse
  mr_exp_exact_check_args(args, mr_inference_args)
  if (!is.data.frame(df.analysis)) stop("df.analysis must be a data frame.", call. = FALSE)
  observed_draws <- bank_size(mr_inference_args$draws, calibration$observed_bank, 2000L, 2L,
                              "Observed")
  conditioning <- paste(
    "Exact native forest-search replay: the family is the native search's status-7 candidates",
    "(effect floor disabled), and every draw applies the native maxeffCons steps in order with",
    "standard errors held at their observed values.")

  # 1. Native search, unchanged, without the released MR option.
  runtime <- mr_exp_exact_runtime()
  if (!is.null(parallel_args)) args$parallel_args <- parallel_args
  args$mr_inference <- FALSE
  args$df.analysis <- df.analysis
  analysis <- do.call(runtime$search, args)
  a <- runtime$saved$search_combinations_parallel
  cons <- runtime$saved$subgroup.consistency
  if (!inherits(analysis, "forestsearch") || is.null(a))
    mismatch("The native search did not complete its candidate enumeration.")
  acall <- analysis$args_call_all

  # Received settings.
  binary <- identical(a$outcome_type, "binary")
  measure <- "HR"
  if (binary) {
    measure <- analysis$effect_measure
    if (is.null(measure)) measure <- acall$effect_measure
    if (!(length(measure) == 1L && isTRUE(measure %in% c("OR", "RR", "RD"))))
      refuse("effect_measure: the native search resolved effect_measure = ", paste(measure, collapse = ", "),
             "; the forest-search route supports \"OR\", \"RR\" or \"RD\" for binary outcomes.")
    if (is.null(a$estimator_fn)) mismatch("The native binary search received no effect estimator.")
  } else {
    if (!is.null(a$outcome_type) && !identical(a$outcome_type, "survival"))
      refuse("outcome_type: the native search received outcome_type = ", a$outcome_type, ".")
    if (!is.null(a$estimator_fn)) refuse("outcome_type: the native search used a GLM estimator.")
  }
  if (!is.null(a$adjust_covariates)) refuse("adjust_covariates: the native search received covariates.")
  if (!identical(a$disable_effect_floor, FALSE))
    refuse("sg_focus: the native search ran with its effect floor disabled.")
  for (flag in c("use_lasso", "use_grf", "use_dina"))
    if (isTRUE(acall[[flag]])) refuse(flag, ": the native search used ", flag, " = TRUE.")
  for (input in c("grf_res", "grf_cuts", "dina_res", "dina_cuts"))
    if (!is.null(analysis[[input]])) refuse(input, ": the native search used cuts from a learner fit.")
  setting <- function(name) if (!is.null(cons) && name %in% names(cons)) cons[[name]] else acall[[name]]
  if (!is.null(cons)) {
    if (!identical(ns$.normalize_sg_focus(cons$sg_focus), "maxeffCons"))
      refuse("sg_focus: the consistency stage received sg_focus = ", cons$sg_focus, ".")
    if (!identical(match.arg(cons$consistency_method, c("resample", "split")), "resample"))
      refuse("consistency_method: the consistency stage received ", cons$consistency_method[1L], ".")
    if (!binary && !is.null(cons$estimator_fn))
      refuse("outcome_type: the consistency stage used a GLM estimator.")
    if (binary && (is.null(cons$estimator_fn) || is.null(cons$glm_resample_spec)))
      mismatch("The native binary consistency stage received no GLM estimator or resampling spec.")
    if (!is.null(cons$stop_threshold))
      refuse("stop_threshold: the consistency stage received stop_threshold = ", cons$stop_threshold,
             "; pass stop_threshold = NULL.")
    if (!identical(as.numeric(cons$stop_Kgroups), Inf))
      refuse("max_subgroups_search: the consistency stage received a finite cap (", cons$stop_Kgroups, ").")
    if (!is.null(cons$adjust_covariates))
      refuse("adjust_covariates: the consistency stage received covariates.")
  } else {
    if (!identical(ns$.normalize_sg_focus(acall$sg_focus), "maxeffCons"))
      refuse("sg_focus: the native search recorded sg_focus = ", acall$sg_focus, ".")
  }
  settings <- list(
    hr.threshold = a$hr.threshold,
    hr.threshold.consistency = setting("hr.threshold"),
    hr.consistency = setting("hr.consistency"),
    gate_threshold = acall$hr.consistency,
    pconsistency.threshold = setting("pconsistency.threshold"),
    pconsistency.digits = setting("pconsistency.digits"),
    m1.threshold = setting("m1.threshold"))
  if (is.null(settings$m1.threshold)) settings$m1.threshold <- Inf
  if (!is.null(cons) && !isTRUE(all.equal(cons$hr.consistency, acall$hr.consistency, tolerance = 0)))
    mismatch("The consistency stage received hr.consistency = ", cons$hr.consistency,
             " but the search recorded ", acall$hr.consistency, ".")
  adverse <- TRUE
  if (binary) {
    # The binary search and consistency stage work on the comparison scale (log
    # for OR/RR, identity for RD): the search threshold is received as such,
    # the consistency-stage re-filter uses the same value, and the
    # has_subgroups gate and the closed-form rate use the resolved
    # consistency threshold (R/forestsearch_main.R:3652-3658, 3713-3737).
    adverse <- if (is.null(acall$adverse_outcome)) TRUE else isTRUE(acall$adverse_outcome)
    natural <- acall$consistency.threshold
    cmp <- if (is.numeric(natural) && length(natural) == 1L)
      (if (measure %in% c("OR", "RR")) log(natural) else natural) else NA_real_
    if (!is.null(cons)) {
      spec_c <- cons$glm_resample_spec
      if (!identical(spec_c$effect_measure, measure) || !identical(isTRUE(spec_c$adverse_outcome), adverse) ||
          !is.null(spec_c$adjust_covariates))
        mismatch("The consistency stage's resampling spec differs from the native search's settings.")
      if (!isTRUE(all.equal(spec_c$comparison_threshold, cmp, tolerance = 0)) ||
          !isTRUE(all.equal(cons$consistency_threshold, cmp, tolerance = 0)))
        mismatch("The consistency stage's comparison threshold (", spec_c$comparison_threshold,
                 ") differs from the recorded consistency threshold (", cmp, ").")
      if (!isTRUE(all.equal(cons$hr.threshold, a$hr.threshold, tolerance = 0)))
        mismatch("The consistency stage's effect threshold differs from the search's.")
    }
    settings$hr.threshold.consistency <- a$hr.threshold
    settings$gate_threshold <- cmp
    settings$comparison_threshold <- cmp
    settings$additive <- TRUE
  }
  for (nm in setdiff(names(settings), "additive"))
    if (!is.numeric(settings[[nm]]) || length(settings[[nm]]) != 1L || is.na(settings[[nm]]))
      mismatch("The native setting ", nm, " could not be resolved.")

  # 2. Alignment: the search's vectors are the analysis data's columns, in order.
  id.name <- if (is.null(acall$id.name)) "id" else acall$id.name
  on <- acall$outcome.name
  en <- acall$event.name
  tn <- acall$treat.name
  n <- nrow(df.analysis)
  same <- function(x, y) length(x) == length(y) && identical(unname(as.numeric(x)), unname(as.numeric(y)))
  # Binary: forestsearch() sets the event vector to 1 for every subject
  # (R/forestsearch_main.R:3469); the outcome is the only response column.
  event_ref <- if (binary) rep(1, n) else df.analysis[[en]]
  if (!all(c(on, if (!binary) en, tn, id.name) %in% names(df.analysis)) ||
      !same(a$yy, df.analysis[[on]]) || !same(a$dd, event_ref) ||
      !same(a$tt, df.analysis[[tn]]) || nrow(a$zz) != n)
    mismatch("Alignment check failed: the native search's outcome, event and treatment vectors ",
             "differ from the analysis data's columns or row order.")
  ids <- as.character(df.analysis[[id.name]])
  if (anyNA(ids) || anyDuplicated(ids) || any(!nzchar(ids)))
    mismatch("Alignment check failed: the analysis subject identifiers are not unique.")
  if (!is.null(cons) && (!same(cons$df$Y, df.analysis[[on]]) || !same(cons$df$Event, event_ref) ||
                         !same(cons$df$Treat, df.analysis[[tn]]) ||
                         !identical(as.character(cons$df$id), ids)))
    mismatch("Alignment check failed: the consistency stage's data differ from the analysis data.")
  if (!is.null(analysis$df.est) && (!same(analysis$df.est[[on]], df.analysis[[on]]) ||
                                    !identical(as.character(analysis$df.est[[id.name]]), ids)))
    mismatch("Alignment check failed: the native df.est differs from the analysis data.")

  # 3. Family.
  en_all <- mr_exp_exact_enumerate(a)
  st <- en_all$table
  # Assertion A: tallies and effect-screen survivors.
  sn <- st$status_native[!is.na(st$status_native)]
  tally <- c(n_evaluated = length(sn), n_passed_variance = sum(sn >= 1L),
             n_passed_prevalence = sum(sn >= 2L), n_passed_redundancy = sum(sn >= 3L),
             n_passed_events = sum(sn >= 4L), n_passed_sample_size = sum(sn >= 5L),
             n_passed_cox = sum(sn >= 6L), n_passed_hr = sum(sn >= 7L))
  fc <- analysis$find.grps$filter_counts
  native_tally <- vapply(names(tally), function(k) as.numeric(fc[[k]]), numeric(1))
  if (!identical(as.numeric(tally), unname(native_tally)))
    mismatch("Assertion A failed: status tallies differ from the native filter_counts (replay ",
             paste(tally, collapse = "/"), "; native ", paste(native_tally, collapse = "/"), ").")
  surv <- which(st$status_native %in% 7L)
  hs <- analysis$find.grps$out.found$hr.subgroups
  hs <- if (is.null(hs)) NULL else as.data.frame(hs, check.names = FALSE)
  native_grp <- if (is.null(hs)) numeric() else hs$grp
  if (!setequal(surv, native_grp) || length(surv) != length(native_grp))
    mismatch("Assertion A failed: the effect-screen survivors differ from the native hr.subgroups.")
  if (length(surv)) {
    row <- do.call(rbind, en_all$result[surv])
    m <- match(surv, native_grp)
    rel <- function(x, y) all(abs(x - y) <= 1e-12 * abs(y))
    if (!identical(row[, 3], as.numeric(hs$n[m])) || !identical(row[, 4], as.numeric(hs$E[m])) ||
        !identical(row[, 5], as.numeric(hs$d1[m])) || !rel(row[, 8], hs$HR[m]) ||
        !rel(row[, 9], hs[["L(HR)"]][m]) || !rel(row[, 10], hs[["U(HR)"]][m]))
      mismatch("Assertion A failed: survivor sizes, events or hazard ratios differ from hr.subgroups.")
  }

  family_rows <- which(st$status_floor_off %in% 7L)
  m1_removed <- integer()
  if (is.finite(settings$m1.threshold)) {
    m1v <- vapply(en_all$result[family_rows], `[`, numeric(1), 6L)
    keep <- !is.na(m1v) & m1v <= settings$m1.threshold
    m1_removed <- family_rows[!keep]
    family_rows <- family_rows[keep]
    if (length(m1_removed) && settings$pconsistency.threshold <= 0)
      refuse("m1.threshold: with pconsistency.threshold <= 0 the has_subgroups gate ranges over ",
             "candidates the finite m1.threshold excludes, which the replay does not reproduce.")
  }
  size_only <- !is.na(st$K) & st$K >= 1L & st$K <= a$maxk & st$n_mem >= a$n.min
  labels_status <- c("0 variance", "1 prevalence", "2 redundancy", "3 event minima",
                     "4 size (n <= n.min)", "5 fit", "6 effect (hr <= hr.threshold)", "7 passed")
  tabulate_status <- function(x) {
    out <- as.integer(table(factor(x, levels = 0:7)))
    c(out, sum(is.na(x)))
  }
  diagnosis <- data.frame(
    native_status = c(labels_status, "not evaluated (K > maxk)"),
    all_enumerated = tabulate_status(st$status_native),
    size_only_family = tabulate_status(st$status_native[size_only]),
    stringsAsFactors = FALSE)
  family_info <- list(diagnosis = diagnosis, status = st,
                      family_size = length(family_rows),
                      size_only_family_size = sum(size_only),
                      m1_removed = st$kk[m1_removed],
                      m1_threshold_acts = is.finite(settings$m1.threshold),
                      n_lt_10_can_act = any(st$n_mem[family_rows] < 10),
                      settings = settings, tally = tally)

  native_members <- which(analysis$grp.consistency$sg.harm.id == 1L)
  native_passers <- analysis$grp.consistency$out_sg$result
  members <- list(selected = native_members,
                  complement = setdiff(seq_len(n), native_members))
  base <- list(analysis = analysis, members = members, subject_id = ids,
               native_mr_added = FALSE, native_mr_reason = NULL, conditioning = conditioning)
  empty_rows <- function(reason) {
    rows <- expand.grid(method = c("Naive unadjusted", "Original normal MR-IJ",
                                   "calibrated_ij", "calibrated_ordinary"),
                        target = c("selected", "complement"), stringsAsFactors = FALSE)
    data.frame(target = rows$target, method = rows$method, estimate = NA_real_,
               lower_95 = NA_real_, upper_95 = NA_real_, lower_95_two_sided = NA_real_,
               upper_95_two_sided = NA_real_, reason = reason, source = "exact replay family",
               observed_usable = NA_integer_, observed_ij_source = NA_character_,
               usable_roots = NA_integer_, outer_draws = NA_integer_, available = FALSE,
               stringsAsFactors = FALSE)
  }

  G <- length(family_rows)
  if (!G) {
    if (length(native_members) || NROW(native_passers))
      mismatch("Assertion B failed: the replay family is empty but the native search selected a subgroup.")
    base$intervals <- empty_rows("The native search selected no subgroup.")
    base$calibration <- list(intervals = base$intervals[0, ], conditioning = conditioning,
                             family = family_info)
    if (!length(native_members)) base$members$complement <- seq_len(n)
    return(base)
  }

  tab <- as.data.frame(do.call(rbind, en_all$result[family_rows]))
  tab <- tab[, 1:10]
  names(tab) <- c("kk", "K", "n", "E", "d1", "m1", "m0", "HR", "L", "U")
  candidates <- stats::setNames(en_all$members[family_rows], st$label[family_rows])
  if (binary) {
    frame <- df.analysis[, c(on, tn), drop = FALSE]
    spec <- list(outcome_type = "binary", effect_measure = measure, treat.name = tn,
                 outcome.name = on, event.name = NULL, offset.name = NULL,
                 adjust_covariates = NULL, adverse_outcome = adverse)
  } else {
    frame <- df.analysis[, c(on, en, tn), drop = FALSE]
    spec <- list(outcome_type = "survival", effect_measure = "HR", treat.name = tn,
                 outcome.name = on, event.name = en, offset.name = NULL,
                 adjust_covariates = NULL, adverse_outcome = TRUE)
  }
  fit <- fs_ff_fit(frame, candidates, spec, include_complement = TRUE, subject_id = ids)
  bad <- which(!is.finite(fit$beta_sub) | !is.finite(fit$se_sub) | !(fit$se_sub > 0) |
                 colSums(!is.finite(fit$Psi[, seq_len(G), drop = FALSE])) > 0L)
  if (length(bad))
    mr_exp_forest_condition("mr_exp_forest_unreplayable",
      "The replay family has ", length(bad), " candidate(s) without a finite coefficient, scale or ",
      "influence (first: ", names(candidates)[bad[1L]], "). The native search would fall back to ",
      "random splitting for such a candidate, which the replay cannot reproduce.")
  gap <- max(abs(fit$beta_sub - if (binary) tab$HR else log(tab$HR)))
  if (!(gap <= 1e-8))
    mismatch("The fitted coefficients differ from the search's ",
             if (binary) "working-scale estimates" else "log hazard ratios", " (max ", gap, ").")

  P <- mr_exp_exact_params(tab, fit$beta_sub, fit$se_sub, settings)
  select <- mr_exp_exact_selector(P)

  # Assertion B at zero perturbation.
  zero <- mr_exp_exact_rule(matrix(fit$beta_sub, ncol = 1L), P, detail = TRUE)
  h0 <- zero$winner
  admitted <- which(zero$admitted[, 1L])
  native_g <- if (NROW(native_passers)) as.numeric(native_passers$g) else numeric()
  if (!setequal(P$kk[admitted], native_g) || length(admitted) != length(native_g))
    mismatch("Assertion B failed: the candidates admitted at zero perturbation (",
             length(admitted), ") are not the native consistency passers (", length(native_g), ").")
  if (length(native_g)) {
    g <- match(native_g, P$kk)
    pc <- round(pmax(0, 2 * stats::pnorm((fit$beta_sub[g] - P$log_hcons) / fit$se_sub[g]) - 1),
                P$digits)
    if (!identical(pc, as.numeric(native_passers$Pcons)))
      mismatch("Assertion B failed: rounded consistency values differ from the native Pcons.")
  }
  if (!length(native_members)) {
    if (!is.na(h0)) mismatch("Assertion B failed: the replay selects a subgroup the native search did not.")
  } else if (is.na(h0) || !setequal(candidates[[h0]], native_members)) {
    mismatch("Assertion B failed: the replay winner's membership differs from the native winner's.")
  }
  assertions <- list(A = "passed", B = "passed", zero_state_admitted = length(admitted),
                     zero_state_winner = if (is.na(h0)) NA_character_ else names(candidates)[h0])
  family_info$assertions <- assertions

  if (is.na(h0)) {
    base$members$complement <- seq_len(n)
    base$intervals <- empty_rows("The native search selected no subgroup.")
    base$calibration <- list(intervals = base$intervals[0, ], conditioning = conditioning,
                             fit = fit, winner = NA_integer_, selector = select,
                             family = family_info)
    return(base)
  }

  # 4. MR from this family with the package's two-level engine.
  outer_size <- bank_size(calibration$outer_draws, calibration$star, 500L, 20L, "Outer")
  inner_size <- bank_size(calibration$inner_draws, calibration[["inner"]], 500L, 2L, "Inner")
  seed <- calibration$seed
  if (is.null(seed)) seed <- 1L
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      abs(seed) > .Machine$integer.max || seed != floor(seed))
    stop("Calibration seed must be a finite integer", call. = FALSE)
  keep <- calibration$keep_winners
  if (is.null(keep)) keep <- FALSE
  if (!is.logical(keep) || length(keep) != 1L || is.na(keep))
    stop("keep_winners must be TRUE or FALSE", call. = FALSE)
  observed_seed <- mr_inference_args$seed
  if (is.null(observed_seed)) observed_seed <- acall$seedit
  if (is.null(calibration$observed_bank)) {
    observed_bank <- mr_exp_exact_observed_bank(n, observed_draws, observed_seed, ids)
  } else {
    observed_bank <- mr_exp_mr_calibration_validate_bank(calibration$observed_bank, "observed_bank", n,
                                                         observed_draws)
    if (!is.null(rownames(observed_bank)) && !identical(rownames(observed_bank), ids))
      stop("observed_bank row names differ from the analysis subject order", call. = FALSE)
  }
  banks <- make_banks(ids, calibration, outer_size, inner_size, seed)

  observed <- fs_ff_observed(fit, select, observed_bank)
  if (!identical(observed$selected_index, h0))
    mismatch("The observed MR selection differs from the zero-perturbation replay winner.")
  cal <- fs_ff_calibrate(fit, select, banks$star, banks$inner, observed, parallel_args = parallel_args)
  if (keep) {
    E <- environment(mr_exp_forestsearch_ci)
    attr(observed$state, "inner_winners") <-
      attr(E$mr_exp_observed_replay_state(fit, select, h0, observed_bank, keep_winners = TRUE),
           "inner_winners")
    attr(cal$states, "inner_winners") <-
      attr(E$mr_exp_calibration_bank(fit, banks$star, banks$inner, select = select,
                                     keep_winners = TRUE, parallel_args = parallel_args),
           "inner_winners")
  }

  est <- observed$estimates
  oi <- observed$intervals
  ci <- cal$intervals
  targets <- c("selected", "complement")
  build <- function(src, src_method, method) {
    r <- src[src$method == src_method, , drop = FALSE]
    r <- r[match(targets, r$target), , drop = FALSE]
    data.frame(target = targets, method = method, estimate = r$estimate,
               lower_95 = r$lower_95, upper_95 = r$upper_95,
               lower_95_two_sided = r$lower_95_two_sided, upper_95_two_sided = r$upper_95_two_sided,
               stringsAsFactors = FALSE)
  }
  native <- rbind(build(oi, "Unadjusted", "Naive unadjusted"),
                  build(oi, "MR-IJ normal", "Original normal MR-IJ"))
  native <- native[order(match(native$target, targets)), , drop = FALSE]
  calibrated <- rbind(build(ci, "MR-IJ calibrated", "calibrated_ij"),
                      build(ci, "MR-SE calibrated", "calibrated_ordinary"))
  calibrated <- calibrated[order(match(calibrated$target, targets)), , drop = FALSE]
  intervals <- rbind(native, calibrated)
  intervals$source <- "exact replay family"
  tix <- match(intervals$target, est$target)
  intervals$observed_usable <- as.integer(est$n_retained[tix])
  intervals$observed_ij_source <- as.character(est$ij_source[tix])
  roots <- ifelse(intervals$method == "calibrated_ij", cal$counts$usable_roots_ij[tix],
                  ifelse(intervals$method == "calibrated_ordinary",
                         cal$counts$usable_roots_ordinary[tix], NA_integer_))
  intervals$usable_roots <- as.integer(roots)
  intervals$outer_draws <- ifelse(grepl("^calibrated", intervals$method), ncol(banks$star), NA_integer_)
  intervals$available <- is.finite(intervals$lower_95_two_sided) & is.finite(intervals$upper_95_two_sided)
  fitted_target <- c(selected = TRUE, complement = is.finite(fit$beta_comp[h0]))
  intervals$reason <- ifelse(intervals$available, NA_character_,
    ifelse(!fitted_target[intervals$target],
           "The complement of the selected subgroup has no fitted coordinate.",
    ifelse(intervals$method != "Naive unadjusted" & intervals$observed_usable %in% 0L,
           "No retained observed draws for this target.",
    ifelse(grepl("^calibrated", intervals$method) & intervals$usable_roots %in% 0L,
           "No finite studentized roots for this target in the outer calibration bank.",
           "Nonfinite endpoint on the working scale."))))
  intervals <- intervals[, c("target", "method", "estimate", "lower_95", "upper_95",
                             "lower_95_two_sided", "upper_95_two_sided", "reason", "source",
                             "observed_usable", "observed_ij_source", "usable_roots",
                             "outer_draws", "available")]
  rownames(intervals) <- NULL

  base$intervals <- intervals
  base$calibration <- list(
    intervals = intervals[grepl("^calibrated", intervals$method), , drop = FALSE],
    conditioning = conditioning, winner = h0, fit = fit, selector = select,
    observed = observed, states = cal$states, counts = cal$counts, quantiles = cal$quantiles,
    bank_sizes = c(observed = ncol(observed_bank), outer = ncol(banks$star), inner = ncol(banks$inner)),
    seed = seed,
    bank_seeds = c(observed = if (is.null(calibration$observed_bank)) observed_seed else NA_integer_,
                   outer = if (is.null(calibration$star)) seed else NA_integer_,
                   inner = if (is.null(calibration[["inner"]])) seed else NA_integer_),
    bank_origins = c(observed = if (!is.null(calibration$observed_bank)) "supplied" else
                       "released MR rule: set.seed(seed), then Gaussian multipliers",
                     outer = if (is.null(calibration$star)) "first calibration substream" else "supplied",
                     inner = if (is.null(calibration[["inner"]])) "second calibration substream" else "supplied"),
    family = family_info)
  base
}
