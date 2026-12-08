# Phase 4 verification of the exact forest-search replay
# (dev/tasks/TASK_fs_exact_forest_replay_v03.md).
#
# Usage, from the repository root, against a built and installed library:
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
#     Rscript development_experimental/forest_ci_fix_2026-12-07/verify.R <library> <check>
#   check: bank | V1 | V2 | V3 | V4 | V5 | V6 | V7
#
# Each check writes its evidence to verify/<check>/ next to this script, prints
# "<check> PASS" or "<check> FAIL" as its last line and exits with status 3 on
# FAIL. V4 reads V3's results; V7 builds the working tree itself.
#
# Data and settings (task, Phase 4): the GBSG data preparation, the forest
# options, the trial generation and the bank construction are those of the
# proof-of-concept script
# development_experimental/exact_replay_poc_2026-12-07/exact_replay_poc.R,
# copied below unchanged (make_banks(), forest_settings(), case 1 and case 2 of
# case_config()). The only adaptation is the one the route requires (task
# section 2b, as in G2.4): mr_inference = TRUE and the MR controls ci_method and
# ij_residual are not passed to mr_exp_forestsearch_ci(); multiplier, draws,
# seed and include_complement are. stop_threshold = NULL is passed explicitly.

argv <- commandArgs(trailingOnly = TRUE)
if (length(argv) < 2L) stop("usage: verify.R <library> <check>")
LIB <- normalizePath(argv[[1]])
CHECK <- argv[[2]]
stopifnot(CHECK %in% c("bank", "V1", "V2", "V3", "V4", "V5", "V6", "V7"))
ROOT <- normalizePath(".")
stopifnot(file.exists(file.path(ROOT, "DESCRIPTION")),
          identical(read.dcf(file.path(ROOT, "DESCRIPTION"))[1, "Package"], c(Package = "forestsearch")))
HERE <- file.path(ROOT, "development_experimental/forest_ci_fix_2026-12-07")
OUT <- file.path(HERE, "verify", CHECK)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
POC_DIR <- file.path(ROOT, "development_experimental/exact_replay_poc_2026-12-07")
POOLS <- "/home/larryleon/Documents/GitHub/fs-post-selection/manuscript_rev2/analyses/gbsg_table3_S7_S9_2026-12-07_v01/results/pools"
REF_LIB <- path.expand("~/R/fs-mr-dev/d7273caf1919")

.libPaths(c(LIB, .libPaths()))
suppressPackageStartupMessages(library(forestsearch, lib.loc = LIB))
stopifnot(startsWith(normalizePath(find.package("forestsearch")), LIB))
suppressPackageStartupMessages(library(data.table))
data.table::setDTthreads(1L)
ns <- asNamespace("forestsearch")
E <- environment(mr_exp_forestsearch_ci)

out_csv <- function(x, name) utils::write.csv(x, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
verdict <- function(pass, detail) {
  cat(sprintf("\n%s: %s\n", CHECK, detail))
  writeLines(c(sprintf("%s %s", CHECK, if (pass) "PASS" else "FAIL"), detail), file.path(OUT, "verdict.txt"))
  cat(sprintf("%s %s\n", CHECK, if (pass) "PASS" else "FAIL"))
  if (!pass) quit(save = "no", status = 3)
}
same_na <- function(x, y) (is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & x == y)

# ---------------------------------------------------------------------------
# From the proof-of-concept script, unchanged.
# ---------------------------------------------------------------------------
make_banks <- function(seed, n, draws = c(observed = 5000L, star = 1000L, inner = 500L)) {
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(seed)
  s1 <- parallel::nextRNGSubStream(.Random.seed)
  s2 <- parallel::nextRNGSubStream(s1)
  s3 <- parallel::nextRNGSubStream(s2)
  draw <- function(stream, B) {
    assign(".Random.seed", stream, envir = .GlobalEnv)
    matrix(stats::rnorm(n * B), n, B)
  }
  list(observed = draw(s1, draws[["observed"]]), star = draw(s2, draws[["star"]]),
       inner = draw(s3, draws[["inner"]]))
}

forest_settings <- function(seed) {
  list(
    outcome.name = "time_months", event.name = "status",
    treat.name = "hormon", id.name = "id", is.RCT = TRUE, est.scale = "hr",
    confounders.name = c("age", "meno", "size", "grade3", "nodes", "pgr", "er"),
    conf.cont_jcuts = list(er = 10, pgr = 10), conf_force = c("er <= 0", "pgr <= 0"),
    n.min = 60, d0.min = 10, d1.min = 10, maxk = 2, hr.threshold = 1,
    stop_threshold = NULL, seedit = seed, quiet = TRUE, mr_inference = TRUE,
    mr_inference_args = list(ci_method = "ij", ij_residual = "two_term",
                             multiplier = "gaussian", draws = 5000L,
                             seed = seed, include_complement = TRUE),
    subgroup_method = "consistency", sg_focus = "maxeffCons",
    consistency_method = "resample", hr.consistency = 1,
    pconsistency.threshold = 0.90, pconsistency.digits = 2,
    parallel_args = list(plan = "sequential", workers = 1L, show_message = FALSE))
}

# Case 1 of the proof of concept: GBSG.
gbsg_case <- function() {
  df <- survival::gbsg
  df <- transform(df, id = seq_len(nrow(df)), time_months = rfstime / 30.4375,
                  grade3 = ifelse(grade == "3", 1, 0))
  seed <- 8316951L
  list(df = df, seed = seed, settings = forest_settings(seed), bank_seed = 8316951L, n = 686L)
}

# Case 2 of the proof of concept, for any trial ID and both settings: the trial
# generation, the grade3 column, the observed columns and the seed rule.
read_dgm <- function(setting) {
  f <- file.path(POOLS, paste0(setting, "_dgm_v01.rds"))
  if (!file.exists(f)) stop("pool file not found: ", f)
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
trial_case <- function(dgm, id, thr = 1, hcons = 1) {
  seed <- 1026120700L + as.integer(id)
  settings <- forest_settings(seed)
  settings$outcome.name <- "y_sim"
  settings$event.name <- "event_sim"
  settings$treat.name <- "treat_sim"
  settings$hr.threshold <- thr
  settings$hr.consistency <- hcons
  list(df = make_trial(dgm, id), seed = seed, settings = settings, bank_seed = seed, n = 500L)
}

# ---------------------------------------------------------------------------
# The route, with the section 2b adaptation.
# ---------------------------------------------------------------------------
route_options <- function(S) S[setdiff(names(S), c("mr_inference", "mr_inference_args", "parallel_args"))]
route_mr_args <- function(S, draws) {
  a <- S$mr_inference_args[c("multiplier", "draws", "seed", "include_complement")]
  a$draws <- as.integer(draws)
  a
}
SEQ <- list(plan = "sequential", workers = 1L, show_message = FALSE)

run_route <- function(cs, banks) {
  S <- cs$settings
  do.call(mr_exp_forestsearch_ci, c(list(cs$df), route_options(S), list(
    mr_inference_args = route_mr_args(S, ncol(banks$observed)),
    calibration = list(outer_draws = ncol(banks$star), inner_draws = ncol(banks$inner),
                       seed = cs$seed, observed_bank = banks$observed, star = banks$star,
                       inner = banks$inner),
    parallel_args = SEQ)))
}

# The six procedures for both targets, labelled as the proof of concept's CSVs.
six_procedures <- function(res, star) {
  iv <- res$intervals
  map <- c("Naive unadjusted" = "Unadjusted", "Original normal MR-IJ" = "MR-IJ normal",
           "calibrated_ij" = "MR-IJ calibrated", "calibrated_ordinary" = "MR-SE calibrated")
  a <- data.frame(target = iv$target, method = unname(map[iv$method]), estimate = iv$estimate,
                  lower_95 = iv$lower_95, upper_95 = iv$upper_95,
                  lower_95_two_sided = iv$lower_95_two_sided,
                  upper_95_two_sided = iv$upper_95_two_sided, reason = iv$reason,
                  stringsAsFactors = FALSE)
  b <- NULL
  if (!is.null(res$calibration$fit) && isTRUE(!is.na(res$calibration$winner))) {
    sim <- fs_ff_simultaneous(res, star)$intervals
    b <- data.frame(target = sim$target, method = sim$method, estimate = sim$estimate,
                    lower_95 = sim$lower_95, upper_95 = sim$upper_95,
                    lower_95_two_sided = sim$lower_95_two_sided,
                    upper_95_two_sided = sim$upper_95_two_sided, reason = NA_character_,
                    stringsAsFactors = FALSE)
  }
  x <- rbind(a, b)
  x$available <- is.finite(x$lower_95_two_sided) & is.finite(x$upper_95_two_sided)
  if (!is.null(b)) {
    miss <- which(!x$available & is.na(x$reason))
    fitted_comp <- is.finite(res$calibration$fit$beta_comp[res$calibration$winner])
    x$reason[miss] <- ifelse(x$target[miss] == "complement" & !fitted_comp,
                             "The complement of the selected subgroup has no fitted coordinate.",
                             "Nonfinite simultaneous limit.")
  }
  x
}
PROCS <- c("Unadjusted", "Simultaneous", "MR-simultaneous", "MR-IJ normal",
           "MR-IJ calibrated", "MR-SE calibrated")

human_label <- function(label, confs) {
  if (is.na(label) || !nzchar(label)) return(NA_character_)
  paste(vapply(strsplit(label, " & ", fixed = TRUE)[[1]],
               function(q) ns$FS_labels(q, confs), ""), collapse = " & ")
}
arm_events <- function(df, mem, en, tn) {
  c(d0 = sum(df[[en]][mem] == 1 & df[[tn]][mem] == 0),
    d1 = sum(df[[en]][mem] == 1 & df[[tn]][mem] == 1))
}

# ---------------------------------------------------------------------------
# The route's family and assertion stage without calibration: a scoped copy of
# the route whose make_banks() -- the first call after Assertion B when a
# subgroup is identified -- returns the route's frame instead of drawing the
# calibration banks. Nothing in the namespace or the closure changes.
# ---------------------------------------------------------------------------
stage_through_assertions <- function(cs, observed_draws = 2L) {
  stage <- E$mr_exp_exact_forest_ci
  scope <- new.env(parent = E)
  scope$make_banks <- function(...) {
    fr <- parent.frame()
    stop(structure(class = c("verify_stage_done", "condition"),
                   list(message = "assertions passed", call = NULL, frame = fr)))
  }
  environment(stage) <- scope
  S <- cs$settings
  tryCatch({
    base <- stage(cs$df, route_options(S), route_mr_args(S, observed_draws), list(), SEQ)
    list(identified = FALSE, base = base)
  }, verify_stage_done = function(cnd) {
    fr <- cnd$frame
    list(identified = TRUE, fit = fr$fit, P = fr$P, select = fr$select, h0 = fr$h0,
         family = fr$family_info, candidates = fr$candidates, analysis = fr$analysis)
  })
}

# ===========================================================================
# bank: the observed-bank default is the bank the released MR option draws.
# ===========================================================================
check_bank <- function() {
  # The released option inside forestsearch(mr_inference = TRUE), run through
  # scoped copies: forestsearch() and fs_mr_inference() keep their bodies; the
  # copy of fs_mr_inference() reaches a recorder of .fs_mr_multipliers().
  released_bank <- function(df, S, mr_args, kind) {
    rec <- new.env()
    scope2 <- new.env(parent = ns)
    scope2$.fs_mr_multipliers <- function(n, draws, type) {
      x <- ns$.fs_mr_multipliers(n, draws, type)
      if (is.null(rec$Xi)) { rec$Xi <- x; rec$call <- c(n = n, draws = draws, type = type) }
      x
    }
    fmr <- ns$fs_mr_inference; environment(fmr) <- scope2
    scope1 <- new.env(parent = ns)
    scope1$fs_mr_inference <- fmr
    fsc <- ns$forestsearch; environment(fsc) <- scope1
    do.call(RNGkind, as.list(kind))
    args <- c(list(df.analysis = df), route_options(S),
              list(mr_inference = TRUE, mr_inference_args = mr_args, parallel_args = SEQ))
    fit <- suppressMessages(do.call(fsc, args))
    list(Xi = rec$Xi, call = rec$call, fit = fit, kind_after = RNGkind())
  }
  rows <- list()
  cases <- list(
    gbsg_mersenne = list(cs = gbsg_case(), kind = c("Mersenne-Twister", "Inversion", "Rejection"),
                         mr = list(multiplier = "gaussian", draws = 1000L, seed = 8316951L,
                                   include_complement = TRUE, ci_method = "ij")),
    gbsg_lecuyer = list(cs = gbsg_case(), kind = c("L'Ecuyer-CMRG", "Inversion", "Rejection"),
                        mr = list(multiplier = "gaussian", include_complement = TRUE, ci_method = "ij")),
    h15_20941_lecuyer = list(cs = trial_case(read_dgm("h15"), 20941L),
                             kind = c("L'Ecuyer-CMRG", "Inversion", "Rejection"),
                             mr = list(multiplier = "gaussian", include_complement = TRUE,
                                       ci_method = "ij")))
  for (nm in names(cases)) {
    k <- cases[[nm]]
    S <- k$cs$settings
    r <- released_bank(k$cs$df, S, k$mr, k$kind)
    draws <- if (is.null(k$mr$draws)) 2000L else k$mr$draws
    seed <- if (is.null(k$mr$seed)) S$seedit else k$mr$seed
    ids <- as.character(k$cs$df[[S$id.name]])
    do.call(RNGkind, as.list(k$kind))
    route_bank <- E$mr_exp_exact_observed_bank(nrow(k$cs$df), draws, seed, ids)
    # End to end: the route without a supplied observed bank uses this bank.
    do.call(RNGkind, as.list(k$kind))
    res <- suppressMessages(do.call(mr_exp_forestsearch_ci, c(list(k$cs$df), route_options(S), list(
      mr_inference_args = c(list(multiplier = "gaussian", draws = draws, include_complement = TRUE),
                            if (!is.null(k$mr$seed)) list(seed = k$mr$seed)),
      calibration = list(outer_draws = 20L, inner_draws = 2L, seed = 1L), parallel_args = SEQ))))
    e2e <- NA
    if (isTRUE(!is.na(res$calibration$winner))) {
      obs <- fs_ff_observed(res$calibration$fit, res$calibration$selector, r$Xi)
      e2e <- identical(obs, res$calibration$observed)
    }
    rows[[nm]] <- data.frame(
      case = nm, rng_kind = k$kind[1L], released_n = as.integer(r$call[["n"]]),
      released_draws = as.integer(r$call[["draws"]]), released_type = r$call[["type"]],
      seed_rule = if (is.null(k$mr$seed)) "seedit (mr_inference_args$seed absent)" else "mr_inference_args$seed",
      seed = seed, identical_bank = identical(unname(r$Xi), unname(route_bank)),
      route_observed_equals_released_bank = e2e,
      route_bank_origin = unname(res$calibration$bank_origins["observed"]),
      stringsAsFactors = FALSE)
    print(rows[[nm]])
  }
  tab <- do.call(rbind, rows)
  out_csv(tab, "bank_confirmation")
  verdict(all(tab$identical_bank) && all(tab$route_observed_equals_released_bank %in% TRUE) &&
            all(tab$released_type == "gaussian"),
          sprintf("%d cases; banks identical: %s; route observed MR equals the released bank's: %s",
                  nrow(tab), paste(tab$identical_bank, collapse = "/"),
                  paste(tab$route_observed_equals_released_bank, collapse = "/")))
}

# ===========================================================================
# V1: proof-of-concept regression.
# ===========================================================================
check_V1 <- function() {
  cases <- list(case1 = list(name = "GBSG", make = gbsg_case),
                case2 = list(name = "h15 20941, thresholds 1 / 1",
                             make = function() trial_case(read_dgm("h15"), 20941L)))
  all_rows <- list(); explain <- list(); pass <- TRUE
  cols <- c("estimate", "lower_95", "upper_95", "lower_95_two_sided", "upper_95_two_sided")
  for (cn in names(cases)) {
    cs <- cases[[cn]]$make()
    if (cn == "case2") stopifnot(identical(cs$seed, 1026141641L))
    banks <- make_banks(cs$bank_seed, cs$n)
    t0 <- proc.time()[[3]]
    res <- suppressMessages(run_route(cs, banks))
    secs <- proc.time()[[3]] - t0
    six <- six_procedures(res, banks$star)
    poc <- utils::read.csv(file.path(POC_DIR, cn, "step4_exact_intervals.csv"), stringsAsFactors = FALSE)
    m <- match(paste(poc$target, poc$method), paste(six$target, six$method))
    d <- sapply(cols, function(cc) abs(six[[cc]][m] - poc[[cc]]))
    cmp <- data.frame(case = cn, target = poc$target, procedure = poc$method,
                      route = six$estimate[m], poc = poc$estimate, d, check.names = FALSE)
    names(cmp)[-(1:5)] <- paste0("absdiff_", cols)
    cmp$max_absdiff <- apply(d, 1, max)
    cmp$within_1e8 <- cmp$max_absdiff <= 1e-8
    all_rows[[cn]] <- cmp
    fam <- res$calibration$family
    cat(sprintf("%s: family %d, winner %s (n = %d), assertions %s/%s, %.1f s; max |diff| %.3g\n",
                cases[[cn]]$name, fam$family_size, paste(res$analysis$sg.harm, collapse = " & "),
                length(res$members$selected), fam$assertions$A, fam$assertions$B, secs,
                max(cmp$max_absdiff)))
    # States at which the route's selector and the selector without
    # near-duplicate removal differ (observed bank), and the outcome with the
    # latter, which carries the proof of concept's rule (strict screen,
    # rounded consistency, (-HR, K, order) pick).
    fit <- res$calibration$fit
    P <- environment(res$calibration$selector)$P
    G <- P$G
    P0 <- P; P0$pair_i <- integer(); P0$pair_j <- integer()
    sel0 <- E$mr_exp_exact_selector(P0)
    states <- fit$beta_sub + crossprod(fit$Psi[, seq_len(G), drop = FALSE], banks$observed)
    w <- res$calibration$selector(states)
    w0 <- sel0(states)
    dd <- E$mr_exp_exact_rule(states, P, detail = TRUE)
    p_eff <- ns$.fs_pcons_eff(P$pthr, P$digits)
    poc_sel <- fs_ff_selector_threshold(se = fit$se_sub, c_screen = log(P$hr_threshold),
                                        c_cons = log(P$hr_consistency), p_star = p_eff)
    wp <- poc_sel(states)
    explain[[cn]] <- data.frame(
      case = cn, family = G, observed_draws = ncol(states),
      draws_dup_removal_acted = sum(colSums(dd$removed) > 0L),
      draws_winner_changed_by_dup_removal = sum(!same_na(w, w0)),
      draws_route_vs_poc_selector_differ = sum(!same_na(w, wp)),
      draws_nodup_vs_poc_selector_differ = sum(!same_na(w0, wp)),
      seconds = round(secs, 1), stringsAsFactors = FALSE)
    if (!all(cmp$within_1e8)) {
      # Rerun the engine with the selector without near-duplicate removal.
      obs0 <- fs_ff_observed(fit, sel0, banks$observed)
      cal0 <- fs_ff_calibrate(fit, sel0, banks$star, banks$inner, obs0)
      sim0 <- fs_ff_simultaneous(fit, banks$star, obs0, obs0$selected_index)
      alt <- rbind(fs_ff_unadjusted(fit, obs0$selected_index)[, c("target", "method", cols)],
                   sim0$intervals[, c("target", "method", cols)],
                   obs0$intervals[obs0$intervals$method == "MR-IJ normal", c("target", "method", cols)],
                   cal0$intervals[, c("target", "method", cols)])
      ma <- match(paste(poc$target, poc$method), paste(alt$target, alt$method))
      da <- apply(sapply(cols, function(cc) abs(alt[[cc]][ma] - poc[[cc]])), 1, max)
      explain[[cn]]$nodup_engine_max_absdiff_vs_poc <- max(da)
      explain[[cn]]$explained_by_dup_removal <- max(da) <= 1e-8
      if (!(max(da) <= 1e-8)) pass <- FALSE
    } else {
      explain[[cn]]$nodup_engine_max_absdiff_vs_poc <- NA_real_
      explain[[cn]]$explained_by_dup_removal <- NA
    }
    if (!identical(fam$assertions$A, "passed") || !identical(fam$assertions$B, "passed")) pass <- FALSE
    if (nrow(cmp) != 12L || anyNA(m)) pass <- FALSE
  }
  tab <- do.call(rbind, all_rows)
  ex <- do.call(rbind, explain)
  out_csv(tab, "V1_comparison")
  out_csv(ex, "V1_selector_differences")
  print(tab[, c("case", "target", "procedure", "max_absdiff", "within_1e8")]); print(ex)
  verdict(pass, sprintf("%d of %d values within 1e-8 of the proof of concept; differences explained by near-duplicate removal: %s",
                        sum(tab$within_1e8), nrow(tab), paste(ex$explained_by_dup_removal, collapse = "/")))
}

# ===========================================================================
# V2: the seven pilot trials that stopped, thresholds 1 / 1.
# ===========================================================================
PILOT <- data.frame(
  setting = c("h10", "h10", "h10", "h15", "h15", "h15", "h15"),
  id = c(10970L, 10971L, 10993L, 20941L, 20947L, 20957L, 20995L),
  rule = c("{age <= 53} & {grade3}", "{age <= 46} & {size <= 26}", "{pgr <= 38} & {size <= 20}",
           "{er <= 8} & !{meno}", "{er <= 13} & !{pgr <= 3}", "{pgr <= 78} & {nodes <= 1}",
           "{pgr <= 15} & !{meno}"),
  size = c(67L, 72L, 65L, 65L, 90L, 85L, 76L),
  d0 = c(15L, 19L, 13L, 18L, 25L, 10L, 20L),
  d1 = c(24L, 24L, 21L, 27L, 26L, 23L, 34L), stringsAsFactors = FALSE)

v2_one <- function(i) {
  p <- PILOT[i, ]
  out <- data.frame(setting = p$setting, id = p$id, recorded_rule = p$rule, error = NA_character_,
                    stringsAsFactors = FALSE)
  t0 <- proc.time()[[3]]
  r <- tryCatch({
    cs <- trial_case(read_dgm(p$setting), p$id, 1, 1)
    banks <- make_banks(cs$bank_seed, cs$n)
    res <- suppressMessages(run_route(cs, banks))
    S <- cs$settings
    df <- cs$df
    sel <- res$members$selected
    ev <- arm_events(df, sel, S$event.name, S$treat.name)
    rule <- paste(res$analysis$grp.consistency$out_sg$sg.harm_label, collapse = " & ")
    terms <- function(x) sort(strsplit(x, " & ", fixed = TRUE)[[1]])
    six <- six_procedures(res, banks$star)
    fam <- res$calibration$family
    st <- fam$status
    # The size-only family (proof of concept, Step 5): K in 1..maxk and size >=
    # n.min, fitted without complements, and the proof of concept's threshold
    # selector at zero perturbation.
    an <- res$analysis
    dfe <- an$df.est
    stopifnot(identical(as.character(dfe[[S$id.name]]), as.character(df[[S$id.name]])))
    maxk <- an$args_call_all$maxk
    so <- which(!is.na(st$K) & st$K >= 1L & st$K <= maxk & st$n_mem >= S$n.min)
    mem_of <- function(label) {
      tt <- strsplit(label, " & ", fixed = TRUE)[[1]]
      keep <- rep(TRUE, nrow(dfe))
      for (q in tt) {
        v <- sub(".*\\.", "", q); col <- sub("\\.[01]$", "", q)
        keep <- keep & dfe[[col]] == as.numeric(v)
      }
      which(keep)
    }
    F9 <- stats::setNames(lapply(st$label[so], mem_of), st$label[so])
    stopifnot(identical(lengths(F9, use.names = FALSE), st$n_mem[so]))
    spec <- list(outcome_type = "survival", effect_measure = "HR", treat.name = S$treat.name,
                 outcome.name = S$outcome.name, event.name = S$event.name, offset.name = NULL,
                 adjust_covariates = NULL, adverse_outcome = TRUE)
    fit9 <- fs_ff_fit(df[, c(S$outcome.name, S$event.name, S$treat.name)], F9, spec,
                      include_complement = FALSE, subject_id = as.character(df[[S$id.name]]))
    p_eff <- ns$.fs_pcons_eff(S$pconsistency.threshold, S$pconsistency.digits)
    sel9 <- fs_ff_selector_threshold(se = fit9$se_sub, c_screen = log(S$hr.threshold),
                                     c_cons = log(S$hr.consistency), p_star = p_eff)
    w9 <- sel9(matrix(fit9$beta_sub, ncol = 1L))
    r9 <- so[w9]
    mem9 <- if (is.na(w9)) integer() else F9[[w9]]
    ev9 <- arm_events(df, mem9, S$event.name, S$treat.name)
    data.frame(
      selected_rule = rule, selected_size = length(sel), d0 = ev[["d0"]], d1 = ev[["d1"]],
      rule_matches = identical(terms(rule), terms(p$rule)) && length(sel) == p$size &&
        ev[["d0"]] == p$d0 && ev[["d1"]] == p$d1,
      family = fam$family_size, size_only_family = length(so),
      assertions = paste(fam$assertions$A, fam$assertions$B, sep = "/"),
      calibration_ran = !is.null(res$calibration$states),
      outer_draws = ncol(banks$star), inner_draws = ncol(banks$inner),
      six_available = sum(six$available), six_rows = nrow(six),
      size_only_zero_state_winner = if (is.na(w9)) NA_character_ else
        human_label(st$label[r9], an$confounders.evaluated),
      size_only_winner_size = length(mem9), size_only_winner_d0 = ev9[["d0"]],
      size_only_winner_d1 = ev9[["d1"]],
      size_only_winner_hr = if (is.na(w9)) NA_real_ else exp(fit9$beta_sub[w9]),
      size_only_winner_native_status = if (is.na(w9)) NA_integer_ else st$status_native[r9],
      size_only_winner_status_floor_off = if (is.na(w9)) NA_integer_ else st$status_floor_off[r9],
      size_only_winner_same_members_as_route = !is.na(w9) && setequal(mem9, sel),
      stringsAsFactors = FALSE)
  }, error = function(e) e)
  if (inherits(r, "error")) {
    out$error <- paste(class(r)[1L], conditionMessage(r))
    return(out)
  }
  cbind(out, r, seconds = round(proc.time()[[3]] - t0, 1))
}

check_V2 <- function() {
  rows <- parallel::mclapply(seq_len(nrow(PILOT)), v2_one, mc.cores = nrow(PILOT),
                             mc.preschedule = FALSE)
  tab <- data.table::rbindlist(rows, fill = TRUE)
  out_csv(tab, "V2_pilot_trials")
  print(as.data.frame(tab))
  ok <- all(is.na(tab$error)) && all(tab$rule_matches %in% TRUE) && all(tab$calibration_ran %in% TRUE) &&
    all(tab$assertions == "passed/passed")
  verdict(ok, sprintf("%d of 7 ran without error; %d selected the recorded rule (size, events); calibration ran in %d",
                      sum(is.na(tab$error)), sum(tab$rule_matches %in% TRUE),
                      sum(tab$calibration_ran %in% TRUE)))
}

# ===========================================================================
# V3: breadth, 800 family-and-assertion analyses.
# ===========================================================================
V3_STATES <- 1000L
# Candidates the size-only family (K in 1..maxk, size >= n.min) holds beyond
# the replay family, by the native status that excludes them (effect floor off).
size_only_added <- function(fam, maxk, n_min) {
  st <- fam$status
  so <- !is.na(st$K) & st$K >= 1L & st$K <= maxk & st$n_mem >= n_min
  add <- so & !(st$status_floor_off %in% 7L)
  lv <- c(variance = 0L, prevalence = 1L, redundancy = 2L, event_minima = 3L, size = 4L, fit = 5L)
  x <- vapply(lv, function(v) sum(add & st$status_floor_off %in% v), 1L)
  as.data.frame(as.list(c(size_only_added = sum(add), stats::setNames(x, paste0("added_", names(x))))))
}
v3_one <- function(task) {
  out <- data.frame(setting = task$setting, id = task$id, thresholds = task$label,
                    error = NA_character_, error_class = NA_character_, stringsAsFactors = FALSE)
  t0 <- proc.time()[[3]]
  r <- tryCatch({
    stopifnot(startsWith(normalizePath(find.package("forestsearch")), LIB))
    cs <- trial_case(DGMS[[task$setting]], task$id, task$thr, task$hcons)
    s <- stage_through_assertions(cs)
    t_stage <- proc.time()[[3]] - t0
    fam_info <- if (s$identified) s$family else s$base$calibration$family
    added <- size_only_added(fam_info, cs$settings$maxk, cs$settings$n.min)
    stopifnot(identical(as.integer(fam_info$settings$hr.threshold == task$thr), 1L))
    r0 <- if (!s$identified) {
      fam <- s$base$calibration$family
      data.frame(identified = FALSE, family = fam$family_size,
                 size_only_family = fam$size_only_family_size,
                 assertions = if (is.null(fam$assertions)) "passed (A; no winner)" else
                   paste(fam$assertions$A, fam$assertions$B, sep = "/"),
                 n_lt_10_can_act = fam$n_lt_10_can_act, winner = NA_character_, winner_size = NA_integer_,
                 zero_state_agree = NA, states = NA_integer_, states_disagree = NA_integer_,
                 states_with_winner = NA_integer_, dup_pairs = NA_integer_, states_dup_acted = NA_integer_,
                 states_dup_changed_winner = NA_integer_, seconds_stage = round(t_stage, 1),
                 seconds_selector = NA_real_, seconds_literal = NA_real_, stringsAsFactors = FALSE)
    } else {
      fit <- s$fit; P <- s$P; G <- P$G
      zero <- matrix(fit$beta_sub, ncol = 1L)
      z_ok <- identical(s$select(zero), s$h0) && identical(E$mr_exp_exact_literal(P, fit$beta_sub), s$h0)
      RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
      set.seed(2026620700L + task$id)
      xi <- matrix(stats::rnorm(nrow(cs$df) * V3_STATES), nrow(cs$df))
      states <- fit$beta_sub + crossprod(fit$Psi[, seq_len(G), drop = FALSE], xi)
      ts <- system.time(w <- s$select(states))[["elapsed"]]
      tl <- system.time(wl <- vapply(seq_len(ncol(states)),
                                     function(j) E$mr_exp_exact_literal(P, states[, j]), 1L))[["elapsed"]]
      d <- E$mr_exp_exact_rule(states, P, detail = TRUE)
      P0 <- P; P0$pair_i <- integer(); P0$pair_j <- integer()
      w0 <- E$mr_exp_exact_rule(states, P0)
      data.frame(identified = TRUE, family = s$family$family_size,
                 size_only_family = s$family$size_only_family_size,
                 assertions = paste(s$family$assertions$A, s$family$assertions$B, sep = "/"),
                 n_lt_10_can_act = s$family$n_lt_10_can_act,
                 winner = human_label(s$family$status$label[s$P$kk[s$h0]],
                                      s$analysis$confounders.evaluated),
                 winner_size = length(s$candidates[[s$h0]]), zero_state_agree = z_ok,
                 states = ncol(states), states_disagree = sum(!same_na(w, wl)),
                 states_with_winner = sum(!is.na(w)), dup_pairs = length(P$pair_i),
                 states_dup_acted = sum(colSums(d$removed) > 0L),
                 states_dup_changed_winner = sum(!same_na(w, w0)),
                 seconds_stage = round(t_stage, 1), seconds_selector = round(ts, 3),
                 seconds_literal = round(tl, 1), stringsAsFactors = FALSE)
    }
    cbind(r0, added)
  }, error = function(e) e)
  if (inherits(r, "error")) {
    out$error <- conditionMessage(r)
    out$error_class <- paste(class(r), collapse = "/")
    return(out)
  }
  cbind(out, r, seconds = round(proc.time()[[3]] - t0, 1))
}

check_V3 <- function(workers = 60L) {
  DGMS <<- list(h10 = read_dgm("h10"), h15 = read_dgm("h15"))
  thr <- list(list(label = "1/1", thr = 1, hcons = 1), list(label = "0.90/0.80", thr = 0.90, hcons = 0.80))
  tasks <- list()
  for (st in c("h10", "h15")) {
    ids <- if (st == "h10") 10001:10200 else 20001:20200
    for (th in thr) for (id in ids)
      tasks[[length(tasks) + 1L]] <- list(setting = st, id = id, label = th$label, thr = th$thr,
                                          hcons = th$hcons)
  }
  stopifnot(length(tasks) == 800L)
  t0 <- proc.time()[[3]]
  rows <- parallel::mclapply(tasks, v3_one, mc.cores = workers, mc.preschedule = FALSE)
  wall <- proc.time()[[3]] - t0
  bad <- vapply(rows, function(x) !is.data.frame(x), TRUE)
  if (any(bad)) rows[bad] <- lapply(which(bad), function(i)
    data.frame(setting = tasks[[i]]$setting, id = tasks[[i]]$id, thresholds = tasks[[i]]$label,
               error = paste("worker failure:", paste(format(rows[[i]]), collapse = " ")),
               error_class = "worker", stringsAsFactors = FALSE))
  tab <- data.table::rbindlist(rows, fill = TRUE)
  out_csv(tab, "V3_analyses")
  smry <- tab[, .(analyses = .N, errors = sum(!is.na(error)), identified = sum(identified %in% TRUE),
                  assertions_passed = sum(grepl("^passed", assertions)),
                  zero_state_agree = sum(zero_state_agree %in% TRUE),
                  states_checked = sum(states, na.rm = TRUE),
                  states_disagree = sum(states_disagree, na.rm = TRUE),
                  states_dup_acted = sum(states_dup_acted, na.rm = TRUE),
                  states_dup_changed_winner = sum(states_dup_changed_winner, na.rm = TRUE),
                  trials_dup_changed_winner = sum(states_dup_changed_winner > 0, na.rm = TRUE),
                  family_median = as.numeric(stats::median(family, na.rm = TRUE)),
                  family_min = suppressWarnings(min(family, na.rm = TRUE)),
                  family_max = suppressWarnings(max(family, na.rm = TRUE)),
                  size_only_added_median = as.numeric(stats::median(size_only_added, na.rm = TRUE)),
                  added_variance = sum(added_variance, na.rm = TRUE),
                  added_prevalence = sum(added_prevalence, na.rm = TRUE),
                  added_redundancy = sum(added_redundancy, na.rm = TRUE),
                  added_event_minima = sum(added_event_minima, na.rm = TRUE),
                  added_size = sum(added_size, na.rm = TRUE),
                  added_fit = sum(added_fit, na.rm = TRUE),
                  n_lt_10_can_act = sum(n_lt_10_can_act %in% TRUE),
                  seconds_median = as.numeric(stats::median(seconds, na.rm = TRUE)),
                  selector_seconds_median = as.numeric(stats::median(seconds_selector, na.rm = TRUE)),
                  literal_seconds_median = as.numeric(stats::median(seconds_literal, na.rm = TRUE))),
              by = .(setting, thresholds)]
  out_csv(smry, "V3_summary")
  print(as.data.frame(smry))
  if (any(!is.na(tab$error))) print(as.data.frame(tab[!is.na(error), .(setting, id, thresholds, error_class, error)]))
  writeLines(sprintf("wall-clock %.1f s with %d workers", wall, workers), file.path(OUT, "V3_timing.txt"))
  idf <- tab[identified %in% TRUE]
  ok <- nrow(tab) == 800L && all(is.na(tab$error)) && all(idf$zero_state_agree %in% TRUE) &&
    all(idf$states_disagree == 0L) && all(idf$states == V3_STATES)
  verdict(ok, sprintf("800 analyses, %d errors, %d identified; selector vs literal disagreements: %d of %d states; near-duplicate removal acted in %d states and changed the winner in %d; wall-clock %.0f s",
                      sum(!is.na(tab$error)), nrow(idf), sum(idf$states_disagree), sum(idf$states),
                      sum(idf$states_dup_acted), sum(idf$states_dup_changed_winner), wall))
}

# ===========================================================================
# V4: end to end, first 20 identified trials per setting at 0.90 / 0.80.
# ===========================================================================
v4_one <- function(task) {
  out <- data.frame(setting = task$setting, id = task$id, error = NA_character_, stringsAsFactors = FALSE)
  t0 <- proc.time()[[3]]
  r <- tryCatch({
    stopifnot(startsWith(normalizePath(find.package("forestsearch")), LIB))
    cs <- trial_case(DGMS[[task$setting]], task$id, 0.90, 0.80)
    banks <- make_banks(cs$bank_seed, cs$n)
    res <- suppressMessages(run_route(cs, banks))
    six <- six_procedures(res, banks$star)
    six$setting <- task$setting; six$id <- task$id
    six$rule <- paste(res$analysis$sg.harm, collapse = " & ")
    six$size <- length(res$members$selected)
    six$seconds <- round(proc.time()[[3]] - t0, 1)
    six
  }, error = function(e) e)
  if (inherits(r, "error")) {
    out$error <- paste(class(r)[1L], conditionMessage(r))
    return(out)
  }
  r
}

check_V4 <- function(workers = 40L) {
  DGMS <<- list(h10 = read_dgm("h10"), h15 = read_dgm("h15"))
  v3 <- utils::read.csv(file.path(HERE, "verify", "V3", "V3_analyses.csv"), stringsAsFactors = FALSE)
  v3 <- v3[v3$thresholds == "0.90/0.80" & v3$identified %in% TRUE, ]
  pick <- do.call(rbind, lapply(c("h10", "h15"), function(s) utils::head(v3[v3$setting == s, ][order(v3$id[v3$setting == s]), ], 20L)))
  stopifnot(nrow(pick) == 40L)
  tasks <- lapply(seq_len(nrow(pick)), function(i) list(setting = pick$setting[i], id = pick$id[i]))
  t0 <- proc.time()[[3]]
  rows <- parallel::mclapply(tasks, v4_one, mc.cores = workers, mc.preschedule = FALSE)
  wall <- proc.time()[[3]] - t0
  tab <- data.table::rbindlist(rows, fill = TRUE)
  # rbindlist() keeps only the columns present: with no failed trial there is
  # no error column, and with no successful trial no method column.
  for (cc in c("error", "method")) if (!cc %in% names(tab)) tab[, (cc) := NA_character_]
  out_csv(tab, "V4_intervals")
  errs <- tab[!is.na(tab$error) & is.na(tab$method)]
  rows_ok <- tab[is.na(tab$error) | !is.na(tab$method)]
  gaps <- rows_ok[!rows_ok$available]
  out_csv(gaps, "V4_gaps")
  per_trial <- rows_ok[, .(rows = .N, available = sum(available), rule = rule[1], size = size[1],
                           seconds = seconds[1]), by = .(setting, id)]
  out_csv(per_trial, "V4_per_trial")
  print(as.data.frame(per_trial))
  if (nrow(gaps)) print(as.data.frame(gaps[, .(setting, id, target, method, reason)]))
  writeLines(sprintf("wall-clock %.1f s with %d workers", wall, workers), file.path(OUT, "V4_timing.txt"))
  ok <- nrow(errs) == 0L && nrow(per_trial) == 40L && all(per_trial$rows == 12L) &&
    all(!is.na(gaps$reason) & nzchar(gaps$reason))
  verdict(ok, sprintf("40 trials, %d errors; %d of %d procedure-target rows available; %d gaps, each with a reason: %s; wall-clock %.0f s",
                      nrow(errs), sum(rows_ok$available), nrow(rows_ok), nrow(gaps),
                      all(!is.na(gaps$reason) & nzchar(gaps$reason)), wall))
}

# ===========================================================================
# V5: G2.1 and G2.2 again on this build.
# ===========================================================================
check_V5 <- function() {
  rs <- file.path(R.home("bin"), "Rscript")
  g2 <- file.path(HERE, "g2")
  g1 <- file.path(ROOT, "development_experimental/exact_forest_replay_2026-12-07/g1")
  env <- c("OMP_NUM_THREADS=1", "OPENBLAS_NUM_THREADS=1", "MKL_NUM_THREADS=1")
  run <- function(args, log, lib) {
    st <- system2(rs, args, stdout = file.path(OUT, log), stderr = file.path(OUT, log),
                  env = c(env, paste0("R_LIBS=", lib)))
    last <- utils::tail(readLines(file.path(OUT, log)), 1L)
    list(status = st, last = last)
  }
  r <- list()
  r$identity <- run(c(file.path(g2, "g2_identity.R"), LIB, file.path(OUT, "V5_identity.csv")),
                    "V5_identity.log", LIB)
  r$results_ref <- run(c(file.path(g1, "g1_results.R"), REF_LIB, file.path(OUT, "V5_results_ref.rds")),
                       "V5_results_ref.log", REF_LIB)
  r$results_new <- run(c(file.path(g1, "g1_results.R"), LIB, file.path(OUT, "V5_results_new.rds")),
                       "V5_results_new.log", LIB)
  r$results_cmp <- run(c(file.path(g2, "g2_compare_results.R"), file.path(OUT, "V5_results_ref.rds"),
                         file.path(OUT, "V5_results_new.rds"), file.path(OUT, "V5_results_compare.csv")),
                       "V5_results_compare.log", LIB)
  r$learners_ref <- run(c(file.path(g2, "g2_dina_grf.R"), REF_LIB, file.path(OUT, "V5_learners_ref.rds")),
                        "V5_learners_ref.log", REF_LIB)
  r$learners_new <- run(c(file.path(g2, "g2_dina_grf.R"), LIB, file.path(OUT, "V5_learners_new.rds")),
                        "V5_learners_new.log", LIB)
  r$learners_cmp <- run(c(file.path(g2, "g2_compare_learners.R"), file.path(OUT, "V5_learners_ref.rds"),
                          file.path(OUT, "V5_learners_new.rds"), file.path(OUT, "V5_learners_compare.csv")),
                        "V5_learners_compare.log", LIB)
  diff_fs <- system2("git", c("-C", ROOT, "diff", "--stat", "d7273caf", "--", "R/fs_mr_fixed_family.R"),
                     stdout = TRUE)
  tab <- data.frame(step = names(r), exit_status = vapply(r, `[[`, 1L, "status"),
                    last_line = vapply(r, `[[`, "", "last"), stringsAsFactors = FALSE)
  tab <- rbind(tab, data.frame(step = "git diff d7273caf -- R/fs_mr_fixed_family.R", exit_status = 0L,
                               last_line = if (length(diff_fs)) paste(diff_fs, collapse = " ") else "(empty)"))
  out_csv(tab, "V5_steps")
  print(tab)
  ok <- all(tab$exit_status == 0L) && grepl("G2.1 identity PASS", r$identity$last) &&
    grepl("G2.1 results PASS", r$results_cmp$last) && grepl("G2.2 PASS", r$learners_cmp$last) &&
    !length(diff_fs)
  verdict(ok, paste(tab$step, tab$last_line, sep = ": ", collapse = "; "))
}

# ===========================================================================
# V6: file scope.
# ===========================================================================
check_V6 <- function() {
  g <- function(...) system2("git", c("-C", ROOT, ...), stdout = TRUE)
  released <- g("diff", "--name-status", "v0.5.0", "HEAD", "--", "R", "src", "inst")
  since <- g("diff", "--name-status", "d7273caf", "HEAD")
  parse <- function(x) {
    if (!length(x)) return(data.frame(status = character(), path = character()))
    p <- strsplit(x, "\t", fixed = TRUE)
    data.frame(status = vapply(p, `[`, "", 1L), path = vapply(p, function(z) paste(z[-1L], collapse = " -> "), ""),
               stringsAsFactors = FALSE)
  }
  rel <- parse(released); sin <- parse(since)
  out_csv(rel, "V6_released_files_vs_v0.5.0")
  out_csv(sin, "V6_files_since_d7273caf")
  print(rel); print(sin)
  bad <- rel[!startsWith(rel$status, "A"), ]
  verdict(nrow(bad) == 0L, sprintf("vs v0.5.0 under R src inst: %d added, %d modified or deleted; since d7273caf: %d added, %d modified, %d deleted",
                                   sum(startsWith(rel$status, "A")), nrow(bad), sum(sin$status == "A"),
                                   sum(sin$status == "M"), sum(sin$status == "D")))
}

# ===========================================================================
# V7: build, install, tests and R CMD check.
# ===========================================================================
check_V7 <- function() {
  work <- file.path(tempdir(), "v7")
  dir.create(work, showWarnings = FALSE)
  lib7 <- file.path(work, "lib"); dir.create(lib7, showWarnings = FALSE)
  envs <- c("OMP_NUM_THREADS=1", "OPENBLAS_NUM_THREADS=1",
            "RSTUDIO_PANDOC=/usr/lib/rstudio/resources/app/bin/quarto/bin/tools/x86_64")
  R <- file.path(R.home("bin"), "R"); rs <- file.path(R.home("bin"), "Rscript")
  timed <- function(cmd, args, log, env = envs, wd = work) {
    old <- setwd(wd); on.exit(setwd(old))
    t0 <- proc.time()[[3]]
    st <- system2(cmd, args, stdout = file.path(OUT, log), stderr = file.path(OUT, log), env = env)
    list(status = st, seconds = round(proc.time()[[3]] - t0, 1))
  }
  steps <- list()
  steps$build <- timed(R, c("CMD", "build", "--no-build-vignettes", "--no-manual", ROOT), "V7_build.log")
  tarball <- list.files(work, pattern = "^forestsearch_.*\\.tar\\.gz$", full.names = TRUE)
  stopifnot(length(tarball) == 1L)
  steps$install <- timed(R, c("CMD", "INSTALL", "-l", lib7, tarball), "V7_install.log")
  # The new and updated tests, against the installed build.
  tf <- c("tests/testthat/test-mr-exp-forest-exact.R", "tests/testthat/test-mr-exp-forest-newdata.R")
  code <- sprintf(paste0('library(testthat); library(forestsearch, lib.loc = "%s"); ',
                         'stopifnot(startsWith(normalizePath(find.package("forestsearch")), "%s")); ',
                         'r <- lapply(c(%s), function(f) as.data.frame(test_file(f, reporter = "summary", package = "forestsearch"))); ',
                         'r <- do.call(rbind, r); print(r[, c("file", "test", "nb", "failed", "skipped", "error")]); ',
                         'cat("TESTS", sum(r$nb), "expectations;", sum(r$failed), "failed;", sum(r$error), "errors;", sum(r$skipped), "skipped\\n"); ',
                         'if (sum(r$failed) || any(r$error) || any(r$skipped)) quit(status = 1)'),
                  lib7, normalizePath(lib7), paste(sprintf('"%s"', file.path(ROOT, tf)), collapse = ", "))
  steps$new_tests <- timed(rs, c("-e", shQuote(code)), "V7_new_tests.log", env = c(envs, "NOT_CRAN=true"),
                           wd = ROOT)
  # The package's test suite.
  steps$test_suite <- timed(rs, c("-e", shQuote(paste0(
    'r <- as.data.frame(devtools::test(reporter = "summary", stop_on_failure = FALSE)); ',
    'cat("SUITE", nrow(r), "tests;", sum(r$nb), "expectations;", sum(r$failed), "failed;", ',
    'sum(r$error), "errors;", sum(r$skipped), "skipped;", sum(r$warning), "warnings\\n"); ',
    'write.csv(r[, c("file", "test", "nb", "failed", "skipped", "error", "warning", "real")], "',
    file.path(OUT, "V7_test_suite.csv"), '", row.names = FALSE); ',
    'if (sum(r$failed) || any(r$error)) quit(status = 1)'))), "V7_test_suite.log", wd = ROOT)
  # R CMD check: no manual; vignettes not rebuilt.
  steps$check <- timed(R, c("CMD", "check", "--no-manual", "--no-build-vignettes", "-o", work, tarball),
                       "V7_check.log")
  chk <- readLines(file.path(OUT, "V7_check.log"))
  status_line <- grep("^Status:", chk, value = TRUE)
  # Every WARNING and NOTE with its text.
  starts <- grep("^\\* ", chk)
  flagged <- grep("\\.\\.\\. (WARNING|NOTE|ERROR)$", chk)
  items <- lapply(flagged, function(i) {
    nxt <- starts[starts > i]
    end <- if (length(nxt)) nxt[1L] - 1L else length(chk)
    data.frame(level = sub(".*\\.\\.\\. ", "", chk[i]), check = chk[i],
               text = paste(chk[(i + 1L):end], collapse = "\n"), stringsAsFactors = FALSE)
  })
  items <- if (length(items)) do.call(rbind, items) else
    data.frame(level = character(), check = character(), text = character())
  out_csv(items, "V7_check_findings")
  file.copy(file.path(work, "forestsearch.Rcheck", "00check.log"), file.path(OUT, "V7_00check.log"),
            overwrite = TRUE)
  tab <- data.frame(step = names(steps), exit_status = vapply(steps, `[[`, 1, "status"),
                    seconds = vapply(steps, `[[`, 1, "seconds"), stringsAsFactors = FALSE)
  out_csv(tab, "V7_steps")
  print(tab); print(items[, c("level", "check")]); cat(status_line, "\n")
  ok <- all(tab$exit_status == 0) && !any(items$level == "ERROR")
  verdict(ok, sprintf("%s; %s; %d warnings, %d notes; times (s): %s", paste(tab$step, tab$exit_status, sep = "=", collapse = ", "),
                      paste(status_line, collapse = " "), sum(items$level == "WARNING"),
                      sum(items$level == "NOTE"), paste(tab$step, tab$seconds, sep = "=", collapse = ", ")))
}

DGMS <- NULL
switch(CHECK, bank = check_bank(), V1 = check_V1(), V2 = check_V2(), V3 = check_V3(),
       V4 = check_V4(), V5 = check_V5(), V6 = check_V6(), V7 = check_V7())
