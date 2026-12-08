# Read-only check: do the DINA and GRF routes of mr_exp_forestsearch_ci()
# replay their native clinical stage exactly?
# (dev/tasks/TASK_fs_learner_replay_check_v01.md)
#
# Usage, from the repository root:
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
#     Rscript development_experimental/learner_replay_check_2026-12-08/check.R <case> [workers]
#   case: L1 | L2 | L3 | probe
#
# Nothing here changes the package. The installed build at FS_LIB is loaded
# read-only. The replay's family, clinical fit and selector are obtained from
# the route's own engine functions (environment(mr_exp_forestsearch_ci)):
# mr_exp_native_reference() runs the native identifier with native MR exactly as
# the route does, mr_exp_native_calibration_fit() builds the replay's clinical
# fit, and mr_exp_native_learner_selector() is the replay's selector. The full
# calibration (1,000 x 500 states) is not run: the checks need the family, the
# coefficients, the influence matrix and the selector only.
#
# The literal native clinical rule is run as scoped copies of the native
# functions .dina_reselect_on_effect() / .grf_reselect_on_effect(): the copy's
# enclosure is a fresh environment whose parent is the package namespace, with
# one binding added, .fs_mr_pieces(), which returns the perturbed clinical
# coefficient of the candidate whose membership it is given. Every other line,
# including membership, the <6 rule, the admission floor and the ranking, is the
# installed native code. The namespace is not altered.

argv <- commandArgs(trailingOnly = TRUE)
CASE <- if (length(argv)) argv[[1]] else "probe"
# Worker counts. The spec capped the task at 8 workers; Larry lifted that cap
# in chat on 2026-12-08 (the machine was otherwise idle). WORKERS analyses run
# at once; each splits its 1,000 literal-native states over INNER forks.
WORKERS <- if (length(argv) >= 2L) as.integer(argv[[2]]) else 8L
INNER <- if (length(argv) >= 3L) as.integer(argv[[3]]) else 1L
stopifnot(CASE %in% c("L1", "L2", "L3", "probe"), WORKERS >= 1L, INNER >= 1L,
          WORKERS * INNER <= 120L)

FS_LIB <- normalizePath("~/R/fs-mr-dev/44a7c2c40f02")
FS_SHA <- "44a7c2c40f028534612192c371400cc0eb617ab6"
ROOT <- normalizePath(".")
stopifnot(identical(read.dcf(file.path(ROOT, "DESCRIPTION"))[1, "Package"], c(Package = "forestsearch")))
HERE <- file.path(ROOT, "development_experimental/learner_replay_check_2026-12-08")
OUT <- file.path(HERE, "results")
dir.create(OUT, showWarnings = FALSE)
POOLS <- "/home/larryleon/Documents/GitHub/fs-post-selection/manuscript_rev2/analyses/gbsg_table3_S7_S9_2026-12-07_v01/results/pools"
S7_DIR <- file.path(ROOT, "development_experimental/learner_table1_2026-12-03")

.libPaths(c(FS_LIB, .libPaths()))
suppressPackageStartupMessages(library(forestsearch, lib.loc = FS_LIB))
loaded <- normalizePath(dirname(getNamespaceInfo("forestsearch", "path")))
sha <- utils::packageDescription("forestsearch", lib.loc = FS_LIB)$RemoteSha
if (!identical(loaded, FS_LIB) || !identical(sha, FS_SHA))
  stop("INFRASTRUCTURE: wrong forestsearch build loaded: ", loaded, " ", sha)
ns <- asNamespace("forestsearch")
E <- environment(mr_exp_forestsearch_ci)

N_STATES <- 1000L

# ---------------------------------------------------------------------------
# Data and settings
# ---------------------------------------------------------------------------
# Table 4, as written out in fs-post-selection's
# manuscript_rev2/analyses/table4_gbsg_2026-12-08_v01/table4_gbsg_v01.qmd
# (chunk "settings"). calibration and parallel_args are route controls, not
# identifier settings; the calibration is not run here (see header).
table4_settings <- function(seed) {
  common <- list(
    outcome.name = "time_months", event.name = "status",
    treat.name = "hormon", id.name = "id", is.RCT = TRUE, est.scale = "hr",
    confounders.name = c("age", "meno", "size", "grade3", "nodes", "pgr", "er"),
    conf.cont_jcuts = list(er = 10, pgr = 10), conf_force = c("er <= 0", "pgr <= 0"),
    n.min = 60, d0.min = 10, d1.min = 10, maxk = 2, hr.threshold = 1,
    stop_threshold = NULL, seedit = seed, quiet = TRUE, mr_inference = TRUE,
    mr_inference_args = list(ci_method = "ij", ij_residual = "two_term",
                             multiplier = "gaussian", draws = 5000L,
                             seed = seed, include_complement = TRUE))
  list(DINA = c(common, list(subgroup_method = "dina", sg_focus = "eff",
                             dina_select_statistic = "effect")),
       GRF = c(common, list(subgroup_method = "grf", sg_focus = "eff", grf_selection = "frontier",
                            grf_select_statistic = "effect", grf_depth = 2L, dmin.grf = 0)))
}

gbsg_data <- function() {
  df <- survival::gbsg
  df <- transform(df, id = seq_len(nrow(df)), time_months = rfstime / 30.4375,
                  grade3 = ifelse(grade == "3", 1, 0))
  stopifnot(nrow(df) == 686L, sum(df$status) == 299L)
  df
}

# L2: the trial generation of forestsearch v03's verification
# (development_experimental/forest_ci_fix_2026-12-07/verify.R, make_trial() and
# trial_case()), unchanged; Table 4's DINA and GRF settings with the trial's
# column names and seed rule.
read_dgm <- function(setting) {
  f <- file.path(POOLS, paste0(setting, "_dgm_v01.rds"))
  if (!file.exists(f)) stop("INFRASTRUCTURE: pool file not found: ", f)
  readRDS(f)
}
make_trial <- function(dgm, id) {
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  d <- simulate_from_dgm(dgm, n = 500, analysis_time = 84, cens_adjust = log(1.5),
                         seed = 2026120700L + id)
  d$grade3 <- as.integer(d$grade == 3)
  observed <- d[, c("id", "y_sim", "event_sim", "treat_sim",
                    "er", "age", "meno", "pgr", "nodes", "size", "grade3")]
  rownames(observed) <- NULL
  observed
}
trial_settings <- function(id) {
  seed <- 1026120700L + as.integer(id)
  s <- table4_settings(seed)
  lapply(s, function(a) {
    a$outcome.name <- "y_sim"; a$event.name <- "event_sim"; a$treat.name <- "treat_sim"
    a
  })
}

# L3: Section S7's generator and settings, sourced read-only from
# development_experimental/learner_table1_2026-12-03/trial.R; the data stream of
# replicate 1 at each gap is the one run_campaign.R assigns (seed 681203,
# successive L'Ecuyer streams, job index 3 * (replicate - 1) + gap index).
s7_env <- function() {
  env <- new.env()
  sys.source(file.path(S7_DIR, "trial.R"), envir = env)
  env
}
s7_streams <- function(n) {
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(681203L)
  streams <- vector("list", n)
  streams[[1L]] <- .Random.seed
  if (n >= 2L) for (j in 2:n) streams[[j]] <- parallel::nextRNGStream(streams[[j - 1L]])
  streams
}

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
key_of <- function(ix) paste(sort.int(as.integer(ix)), collapse = ",")

# Membership of a native candidate-table row by the native clinical stage's own
# rule: DINA .dina_reselect_on_effect() lines 1228-1240 (".fs_mr_members_from_conj"
# with "<=" / ">="); GRF .grf_reselect_on_effect() lines 1749-1753
# (.grf_sg_def_from_candidate + .grf_evaluate_subgroup).
native_row_members <- function(tab, df, learner) {
  lapply(seq_len(nrow(tab)), function(i) {
    if (learner == "DINA") {
      op1 <- if (identical(as.character(tab$d1[i]), "left")) "<=" else ">="
      comps <- list(data.frame(variable = as.character(tab$v1[i]), op = op1,
                               value = as.numeric(tab$c1[i]), stringsAsFactors = FALSE))
      if (!is.na(tab$v2[i])) {
        op2 <- if (identical(as.character(tab$d2[i]), "left")) "<=" else ">="
        comps[[2L]] <- data.frame(variable = as.character(tab$v2[i]), op = op2,
                                  value = as.numeric(tab$c2[i]), stringsAsFactors = FALSE)
      }
      tryCatch(ns$.fs_mr_members_from_conj(df, do.call(rbind, comps)), error = function(e) integer(0))
    } else {
      sgd <- tryCatch(ns$.grf_sg_def_from_candidate(tab[i, , drop = FALSE]), error = function(e) NULL)
      if (is.null(sgd)) return(integer(0))
      tryCatch(which(ns$.grf_evaluate_subgroup(sgd, df) == 0L), error = function(e) integer(0))
    }
  })
}

# Scoped copy of the native clinical stage. `lookup` maps a membership key to a
# column of `values`; .fs_mr_pieces() returns that perturbed coefficient.
native_clinical_runner <- function(learner, log_scale) {
  scope <- new.env(parent = ns)
  fun <- get(if (learner == "DINA") ".dina_reselect_on_effect" else ".grf_reselect_on_effect",
             envir = ns, inherits = FALSE)
  environment(fun) <- scope
  scope$.state <- new.env(parent = emptyenv())
  scope$.fs_mr_pieces <- function(df_sub, spec) {
    st <- get(".state", envir = parent.env(environment()))
    k <- st$lookup[[paste(sort.int(as.integer(rownames(df_sub))), collapse = ",")]]
    if (is.null(k)) return(NULL)
    list(beta_hat = st$values[k], log_scale = st$log_scale)
  }
  environment(scope$.fs_mr_pieces) <- new.env(parent = scope)
  scope$.state$log_scale <- log_scale
  # Memoized membership. The native membership functions are deterministic
  # functions of (definition, data), and the data are fixed within an analysis,
  # so caching their value by the exact definition returns the native result
  # unchanged; it only avoids recomputing it on every state. The cache key holds
  # every variable, operator and value at full precision (sprintf %.17g).
  memo <- new.env(hash = TRUE, parent = emptyenv())
  conj_key <- function(cj) paste(cj$variable, cj$op, sprintf("%.17g", as.numeric(cj$value)), collapse = "&")
  if (learner == "DINA") {
    scope$.fs_mr_members_from_conj <- function(df, cj) {
      k <- conj_key(cj)
      v <- memo[[k]]
      if (is.null(v)) { v <- ns$.fs_mr_members_from_conj(df, cj); assign(k, v, envir = memo) }
      v
    }
  } else {
    scope$.grf_evaluate_subgroup <- function(def, df) {
      k <- paste(vapply(def$conjunctions, conj_key, ""), collapse = "|")
      v <- memo[[k]]
      if (is.null(v)) { v <- ns$.grf_evaluate_subgroup(def, df); assign(k, v, envir = memo) }
      v
    }
  }
  list(fun = fun, state = scope$.state)
}

# ---------------------------------------------------------------------------
# One analysis
# ---------------------------------------------------------------------------
analyse <- function(case, label, learner, df, args, state_seed, literal_states = N_STATES) {
  t0 <- proc.time()[["elapsed"]]
  row <- list(case = case, analysis = label, learner = learner, n = nrow(df))
  args$df.analysis <- df
  args$parallel_args <- list(plan = "sequential", workers = 1L, show_message = FALSE)
  # As the route does for a new analysis (R/mr_exp_forestsearch_ci.R:98-114).
  if (is.null(args$mr_inference_args$multiplier)) args$mr_inference_args$multiplier <- "gaussian"
  if (is.null(args$mr_inference_args$include_complement)) args$mr_inference_args$include_complement <- TRUE
  ref <- suppressMessages(E$mr_exp_native_reference(args))
  row$seconds_native <- proc.time()[["elapsed"]] - t0
  an <- ref$analysis
  mr <- an[["mr_inference"]]
  selected <- ref$members$selected
  row$native_identified <- length(selected) > 0L
  row$native_n_selected <- length(selected)
  row$native_mr_reason <- if (is.null(ref$native_mr_reason)) NA_character_ else paste(ref$native_mr_reason, collapse = " ")
  out_sg <- an$grp.consistency$out_sg
  tab <- if (learner == "DINA") out_sg$candidates else out_sg$candidates
  if (!row$native_identified || is.null(ref$context)) {
    row$status <- "native identified no subgroup or no MR context"
    row$seconds <- proc.time()[["elapsed"]] - t0
    return(list(summary = as.data.frame(row, stringsAsFactors = FALSE)))
  }
  x <- ref$context
  df_mr <- x$df
  floor <- x$admission$effect_floor
  row$effect_floor <- if (is.null(floor)) NA_real_ else floor
  row$has_consistency_floor <- !is.null(x$admission$consistency)
  row$reselection <- mr$settings$reselection
  row$selection_rule <- mr$settings$selection_rule

  # Replay clinical fit and selector, as mr_exp_native_calibration() builds them
  # (inst/mr-exp/mr_exp_native_calibration.R:120-134).
  fit <- E$mr_exp_native_calibration_fit(df_mr, x$candidates, x$selected_members, x$spec,
                                         ref$assembled, ref$subject_id, TRUE)
  selector <- E$mr_exp_native_learner_selector(fit, x$admission, mr$settings, x$effect_neighborhood)
  G <- length(fit$beta_sub)
  rkeys <- vapply(fit$candidates, key_of, "")
  row$replay_family <- G
  row$replay_family_unique <- length(unique(rkeys))
  row$replay_has_appended_H <- ".selected_H" %in% fit$labels
  row$replay_nonfinite_beta <- sum(!is.finite(fit$beta_sub))
  row$replay_full_cohort <- sum(lengths(fit$candidates) == nrow(df_mr))
  row$replay_comp_unfit <- sum(!is.finite(fit$beta_comp))

  # ---- Native clinical stage: the rows it evaluated -------------------------
  stopifnot(is.data.frame(tab), "sel_effect" %in% names(tab))
  nmem <- native_row_members(tab, df_mr, learner)
  nsize <- lengths(nmem)
  nkeys <- vapply(nmem, key_of, "")
  seff <- tab$sel_effect
  evaluated <- which(is.finite(seff))
  row$native_table_rows <- nrow(tab)
  row$native_evaluated <- length(evaluated)
  row$native_not_evaluated_lt6 <- sum(!is.finite(seff) & nsize < 6L)
  row$native_not_evaluated_fit <- sum(!is.finite(seff) & nsize >= 6L)
  row$native_rows_lt_nmin <- sum(nsize < args$n.min)
  row$native_full_cohort <- sum(nsize == nrow(df_mr))

  # ---- Check A: family by membership ---------------------------------------
  nev_keys <- nkeys[evaluated]
  # multiset comparison
  tn <- table(nev_keys); tr <- table(rkeys)
  all_k <- union(names(tn), names(tr))
  cn <- as.integer(tn[all_k]); cn[is.na(cn)] <- 0L
  cr <- as.integer(tr[all_k]); cr[is.na(cr)] <- 0L
  row$A_extras_in_replay <- sum(pmax(cr - cn, 0L))
  row$A_missing_from_replay <- sum(pmax(cn - cr, 0L))
  # Of the missing, by the criterion responsible
  miss_rows <- evaluated[!(nev_keys %in% rkeys)]
  row$A_missing_lt_nmin <- sum(nsize[miss_rows] < args$n.min)
  row$A_missing_other <- length(miss_rows) - row$A_missing_lt_nmin
  row$A_order_identical <- identical(unname(nev_keys), unname(rkeys))
  # Coefficients agree on shared keys
  m <- match(rkeys, nkeys)
  row$A_max_abs_beta_diff <- if (any(!is.na(m))) max(abs(fit$beta_sub[!is.na(m)] - seff[m[!is.na(m)]])) else NA_real_

  # ---- Check B: zero perturbation -------------------------------------------
  h0 <- selector(matrix(fit$beta_sub, ncol = 1L))
  row$B_replay_winner_matches_native <- !is.na(h0) && setequal(fit$candidates[[h0]], selected)
  adm_replay <- if (is.null(floor)) seq_len(G) else which(fit$beta_sub >= floor)
  adm_native <- if (learner == "DINA") {
    if (is.null(floor)) evaluated else evaluated[seff[evaluated] >= floor]
  } else {
    # .grf_reselect_on_effect(): natural-scale effect vs exp(floor) (lines 1766-1778)
    eff_n <- if (fit$log_scale) exp(seff) else seff
    dmin <- if (is.null(floor)) (if (fit$log_scale) 1 else 0) else if (fit$log_scale) exp(floor) else floor
    evaluated[eff_n[evaluated] >= dmin]
  }
  row$B_admitted_replay <- length(adm_replay)
  row$B_admitted_native <- length(adm_native)
  row$B_native_admitted_n_stored <- if (is.null(out_sg$admitted_n)) NA_integer_ else as.integer(out_sg$admitted_n)
  row$B_admitted_sets_equal <- identical(sort(unname(rkeys[adm_replay])), sort(unname(nkeys[adm_native])))

  # ---- Check C: perturbed states --------------------------------------------
  old <- RNGkind()[1]
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(state_seed)
  xi <- matrix(stats::rnorm(nrow(df_mr) * N_STATES), nrow(df_mr), N_STATES)
  RNGkind(old)
  states <- fit$beta_sub + crossprod(fit$Psi[, seq_len(G), drop = FALSE], xi)
  rw <- selector(states)
  replay_win_key <- ifelse(is.na(rw), NA_character_, rkeys[pmax(rw, 1L)])

  # Literal native clinical stage on each state, discovery held fixed.
  runner <- native_clinical_runner(learner, fit$log_scale)
  lookup <- new.env(hash = TRUE, parent = emptyenv())
  for (j in seq_len(G)) if (is.null(lookup[[rkeys[j]]])) assign(rkeys[j], j, envir = lookup)
  runner$state$lookup <- lookup
  df_lit <- df_mr
  rownames(df_lit) <- NULL  # so rownames(df[mem, ]) are the row indices
  common_args <- list(df = df_lit, outcome_type = an$outcome_type, effect_measure = x$spec$effect_measure,
                      treat.name = x$spec$treat.name, outcome.name = x$spec$outcome.name,
                      event.name = x$spec$event.name, offset.name = x$spec$offset.name,
                      adjust_covariates = x$spec$adjust_covariates,
                      adverse_outcome = x$spec$adverse_outcome,
                      effect_neighborhood = x$effect_neighborhood,
                      selection_rule = x$selection_rule_default,
                      admission = an$admission)
  base_obj <- out_sg
  # Cleared so a native fallback (no scorable candidate: the stored winner is
  # returned unchanged) is visible as a missing select_statistic.
  base_obj$select_statistic <- NULL
  if (learner == "DINA") {
    # The DINA tau-hat winner returned by dina_subgroup() is what the native code
    # receives; the effect re-selection overwrites it. Use the stored candidates
    # table without its sel_effect column (the native call adds it).
    base_obj$candidates$sel_effect <- NULL
    common_args$sg_focus <- an$sg_focus
  } else {
    base_obj$candidates$sel_effect <- NULL
    fr <- switch(an$sg_focus, hr = "eff", hrMaxSG = "effMaxSG", hrMinSG = "effMinSG",
                 maxSG = "maxSG", minSG = "minSG", maxeff = "eff", maxeffCons = "eff")
    common_args$frontier_rule <- fr
  }
  native_win_key <- rep(NA_character_, N_STATES)
  n_lit <- min(literal_states, N_STATES)
  t_lit <- proc.time()[["elapsed"]]
  literal_one <- function(b) {
    runner$state$values <- states[, b]
    if (learner == "DINA") {
      res <- do.call(runner$fun, c(list(sg = base_obj), common_args))
      if (isTRUE(res$found) && identical(res$select_statistic, "effect"))
        return(key_of(which(res$mask)))
    } else {
      res <- do.call(runner$fun, c(list(grf_res = base_obj), common_args))
      if (!is.null(res$sg_def) && identical(res$select_statistic, "effect"))
        return(key_of(which(ns$.grf_evaluate_subgroup(res$sg_def, df_lit) == 0L)))
    }
    NA_character_
  }
  # The states are split into contiguous chunks run in forked workers (INNER per
  # analysis). Each state is evaluated independently from its own coefficient
  # vector; the chunking changes only where it runs, not what it computes.
  chunks <- parallel::splitIndices(n_lit, min(INNER, n_lit))
  parts <- parallel::mclapply(chunks, function(ix) vapply(ix, literal_one, ""),
                              mc.cores = min(INNER, length(chunks)), mc.preschedule = TRUE,
                              mc.set.seed = FALSE)
  if (any(vapply(parts, function(p) !is.character(p), TRUE)))
    stop("literal native stage failed in a worker: ",
         paste(vapply(parts[!vapply(parts, is.character, TRUE)], function(p) paste(format(p), collapse = " "), ""), collapse = "; "))
  native_win_key[unlist(chunks)] <- unlist(parts)
  row$seconds_literal <- proc.time()[["elapsed"]] - t_lit
  # Zero perturbation through the same literal path
  runner$state$values <- fit$beta_sub
  res0 <- if (learner == "DINA") do.call(runner$fun, c(list(sg = base_obj), common_args)) else
    do.call(runner$fun, c(list(grf_res = base_obj), common_args))
  lit0 <- if (learner == "DINA") { if (isTRUE(res0$found)) key_of(which(res0$mask)) else NA } else
    { if (!is.null(res0$sg_def)) key_of(which(ns$.grf_evaluate_subgroup(res0$sg_def, df_lit) == 0L)) else NA }
  row$B_literal_native_zero_matches_native <- identical(lit0, key_of(selected))

  idx <- seq_len(n_lit)
  same <- (is.na(replay_win_key[idx]) & is.na(native_win_key[idx])) |
    (!is.na(replay_win_key[idx]) & !is.na(native_win_key[idx]) & replay_win_key[idx] == native_win_key[idx])
  row$C_states <- n_lit
  row$C_disagreements <- sum(!same)
  row$C_replay_none <- sum(is.na(replay_win_key[idx]))
  row$C_native_none <- sum(is.na(native_win_key[idx]))
  row$C_replay_distinct_winners <- length(unique(stats::na.omit(replay_win_key[idx])))
  row$C_replay_winner_is_observed <- sum(replay_win_key[idx] %in% key_of(selected))
  row$C_replay_winner_full_cohort <- sum(!is.na(rw[idx]) & lengths(fit$candidates)[pmax(rw[idx], 1L)] == nrow(df_mr))
  dis <- NULL
  if (row$C_disagreements) {
    b <- idx[!same]
    dis <- data.frame(case = case, analysis = label, learner = learner, state = b,
                      replay_winner = rw[b], replay_key_size = lengths(fit$candidates)[pmax(rw[b], 1L)],
                      native_key_in_replay = native_win_key[b] %in% rkeys,
                      replay_beta = states[cbind(pmax(rw[b], 1L), b)],
                      native_beta = vapply(b, function(s) {
                        j <- match(native_win_key[s], rkeys); if (is.na(j)) NA_real_ else states[j, s]
                      }, 0), stringsAsFactors = FALSE)
  }

  # ---- Check D: perturbed winners outside the native clinical candidate set --
  win <- replay_win_key[!is.na(replay_win_key)]
  row$D_replay_winners <- length(win)
  row$D_outside_native_set <- sum(!(win %in% nev_keys))
  row$D_share_outside <- if (length(win)) mean(!(win %in% nev_keys)) else NA_real_

  row$status <- "checked"
  row$seconds <- proc.time()[["elapsed"]] - t0
  list(summary = as.data.frame(row, stringsAsFactors = FALSE), disagreements = dis)
}

# ---------------------------------------------------------------------------
# Cases
# ---------------------------------------------------------------------------
case_tasks <- function(case) {
  tasks <- list()
  if (case %in% c("L1", "probe")) {
    s <- table4_settings(8316951L)
    for (lr in c("DINA", "GRF"))
      tasks[[length(tasks) + 1L]] <- list(case = "L1", label = paste0("gbsg_", lr), learner = lr,
                                          make = function() gbsg_data(), args = s[[lr]],
                                          state_seed = 8316951L)
  }
  if (case == "L2") {
    for (st in c("h10", "h15")) {
      ids <- if (st == "h10") 10001:10010 else 20001:20010
      for (id in ids) for (lr in c("DINA", "GRF")) local({
        st_ <- st; id_ <- id
        tasks[[length(tasks) + 1L]] <<- list(case = "L2", label = sprintf("%s_%d_%s", st_, id_, lr),
                                             learner = lr,
                                             make = function() make_trial(read_dgm(st_), id_),
                                             args = trial_settings(id_)[[lr]],
                                             state_seed = 1026120700L + id_)
      })
    }
  }
  if (case == "L3") {
    gaps <- -1:1
    for (g in seq_along(gaps)) for (lr in c("DINA", "GRF")) local({
      g_ <- g; k_ <- gaps[g]; lr_ <- lr
      tasks[[length(tasks) + 1L]] <<- list(case = "L3", label = sprintf("S7_k%+d_rep1_%s", k_, lr_),
        learner = lr_,
        make = function() {
          env <- s7_env()
          streams <- s7_streams(3L)
          env$learner_table1_generate(k_, streams[[g_]])$observed
        },
        args = local({
          env <- s7_env()
          a <- env$learner_table1_args(data.frame(), lr_, env$learner_table1_seeds(k_, 1L, lr_))
          a[setdiff(names(a), c("df.analysis", "calibration", "parallel_args"))]
        }),
        state_seed = 681203L + g_)
    })
  }
  tasks
}

run_task <- function(tk, literal_states = N_STATES) {
  out <- tryCatch({
    df <- tk$make()
    analyse(tk$case, tk$label, tk$learner, df, tk$args, tk$state_seed, literal_states)
  }, error = function(e) {
    if (grepl("^INFRASTRUCTURE", conditionMessage(e))) stop(e)
    list(summary = data.frame(case = tk$case, analysis = tk$label, learner = tk$learner,
                              status = paste("error:", conditionMessage(e)), stringsAsFactors = FALSE))
  })
  out
}

tasks <- case_tasks(CASE)
if (CASE == "probe") {
  for (tk in tasks) {
    r <- run_task(tk, literal_states = 20L)
    print(t(r$summary))
  }
  quit(save = "no")
}
t0 <- proc.time()[["elapsed"]]
res <- parallel::mclapply(tasks, run_task, mc.cores = min(WORKERS, length(tasks)),
                          mc.preschedule = FALSE, mc.set.seed = FALSE)
wall <- proc.time()[["elapsed"]] - t0
bad <- vapply(res, function(r) !is.list(r) || is.null(r$summary), TRUE)
if (any(bad)) stop("INFRASTRUCTURE: worker failure in ", CASE, ": ",
                   paste(vapply(res[bad], function(r) paste(format(r), collapse = " "), ""), collapse = "; "))
summ <- do.call(rbind, lapply(res, function(r) {
  s <- r$summary
  s
}) |> (\(l) { cols <- unique(unlist(lapply(l, names)))
  lapply(l, function(s) { for (c in setdiff(cols, names(s))) s[[c]] <- NA; s[cols] }) })())
dis <- do.call(rbind, lapply(res, `[[`, "disagreements"))
utils::write.csv(summ, file.path(OUT, paste0(CASE, "_summary.csv")), row.names = FALSE)
if (!is.null(dis)) utils::write.csv(dis, file.path(OUT, paste0(CASE, "_disagreements.csv")), row.names = FALSE)
writeLines(c(sprintf("case %s: %d analyses, workers %d (x %d inner for literal states), wall-clock %.1f s",
                     CASE, length(tasks), min(WORKERS, length(tasks)), INNER, wall),
             sprintf("build %s %s", loaded, sha)),
           file.path(OUT, paste0(CASE, "_timing.txt")))
cat(sprintf("%s done: %d analyses in %.1f s\n", CASE, length(tasks), wall))
