# Exact forest-search replay: one-case proof of concept (TASK_fs_exact_replay_poc_v01).
#
# Usage (from the repository root):
#   R_LIBS=~/R/fs-mr-dev/d7273caf1919 Rscript \
#     development_experimental/exact_replay_poc_2026-12-07/exact_replay_poc.R <case> <step>
#   case: 1 | 2 | 2b      step: 1 | 2 | 3 | 4 | 5
#
# Each step reads the objects the previous steps saved in the scratch directory
# (SCRATCH below) and writes its CSV outputs to <folder>/case<case>/. A gate
# that fails writes its evidence, prints GATE FAIL and exits with status 3.
#
# Nothing here modifies the package: internal functions of the installed build
# are called through its namespace; search_combinations_parallel() is traced
# only to capture its arguments.

LIB <- path.expand("~/R/fs-mr-dev/d7273caf1919")
SHA <- "d7273caf1919b30e93382af7d2cb328264a5a422"
.libPaths(c(LIB, .libPaths()))
suppressPackageStartupMessages(library(forestsearch, lib.loc = LIB))
stopifnot(identical(packageDescription("forestsearch", lib.loc = LIB)$RemoteSha, SHA),
          identical(normalizePath(dirname(find.package("forestsearch"))), normalizePath(LIB)))
suppressPackageStartupMessages(library(data.table))
ns <- asNamespace("forestsearch")

argv <- commandArgs(trailingOnly = TRUE)
CASE <- argv[[1]]
STEP <- argv[[2]]
stopifnot(CASE %in% c("1", "2", "2b"), STEP %in% c("1", "2", "3", "4", "5"))
OUT <- file.path("development_experimental/exact_replay_poc_2026-12-07", paste0("case", CASE))
SCRATCH <- file.path(Sys.getenv("POC_SCRATCH", "/tmp/claude-1000/s/930826455391/scratchpad/poc"),
                     paste0("case", CASE))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(SCRATCH, showWarnings = FALSE, recursive = TRUE)
scr <- function(name) file.path(SCRATCH, paste0(name, ".rds"))
out_csv <- function(x, name) utils::write.csv(x, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
gate_log <- function(gate, pass, detail) {
  rec <- data.frame(case = CASE, gate = gate, result = if (pass) "PASS" else "FAIL",
                    detail = detail, stringsAsFactors = FALSE)
  f <- file.path(OUT, "gates.csv")
  old <- if (file.exists(f)) utils::read.csv(f, stringsAsFactors = FALSE) else NULL
  if (!is.null(old)) old <- old[old$gate != gate, , drop = FALSE]
  utils::write.csv(rbind(old, rec), f, row.names = FALSE)
  cat(sprintf("\n== GATE %s: %s -- %s\n", gate, rec$result, detail))
  if (!pass) {
    cat("GATE FAIL: stopping.\n")
    quit(save = "no", status = 3)
  }
}
timing_log <- function(what, secs) {
  f <- file.path(OUT, "timings.csv")
  old <- if (file.exists(f)) utils::read.csv(f, stringsAsFactors = FALSE) else NULL
  if (!is.null(old)) old <- old[old$what != what, , drop = FALSE]
  utils::write.csv(rbind(old, data.frame(case = CASE, what = what, elapsed_sec = round(secs, 2))),
                   f, row.names = FALSE)
}

# ---------------------------------------------------------------------------
# Banks (task text, verbatim)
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

# ---------------------------------------------------------------------------
# Case configuration
# ---------------------------------------------------------------------------
# Forest settings of gbsg_example("forest") in
# development_experimental/learner_ci_2026-12-03/three_method_installed_ci/examples.R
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

case_config <- function(case) {
  if (case == "1") {
    df <- survival::gbsg
    df <- transform(df, id = seq_len(nrow(df)), time_months = rfstime / 30.4375,
                    grade3 = ifelse(grade == "3", 1, 0))
    seed <- 8316951L
    settings <- forest_settings(seed)
    return(list(df = df, seed = seed, settings = settings, bank_seed = 8316951L, n = 686L))
  }
  pool <- "/home/larryleon/Documents/GitHub/fs-post-selection/manuscript_rev2/analyses/gbsg_table3_S7_S9_2026-12-07_v01/results/pools/h15_dgm_v01.rds"
  if (file.exists(pool)) {
    dgm <- readRDS(pool)
    dgm_source <- "read from pool file (read-only)"
  } else {
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    k   <- calibrate_k_inter(target_hr_harm = 1.5, model = "alt", use_ahr = FALSE)
    dgm <- setup_gbsg_dgm(model = "alt", k_inter = k, n_super = 100000L, seed = 8316951L)
    dgm <- compute_dgm_cde(dgm)
    dgm_source <- "rebuilt"
  }
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  d <- simulate_from_dgm(dgm, n = 500, analysis_time = 84, cens_adjust = log(1.5),
                         seed = 2026120700L + 20941L)
  d$grade3 <- as.integer(d$grade == 3)
  observed <- d[, c("id", "y_sim", "event_sim", "treat_sim",
                    "er", "age", "meno", "pgr", "nodes", "size", "grade3")]
  rownames(observed) <- NULL
  seed <- 1026141641L
  settings <- forest_settings(seed)
  settings$outcome.name <- "y_sim"
  settings$event.name <- "event_sim"
  settings$treat.name <- "treat_sim"
  if (case == "2b") {
    settings$hr.threshold <- 0.90
    settings$hr.consistency <- 0.80
  }
  list(df = observed, seed = seed, settings = settings, bank_seed = 1026141641L, n = 500L,
       dgm_source = dgm_source)
}

get_config <- function() {
  f <- scr("config")
  if (file.exists(f)) return(readRDS(f))
  cfg <- case_config(CASE)
  stopifnot(nrow(cfg$df) == cfg$n)
  cfg$banks <- make_banks(cfg$bank_seed, cfg$n)
  saveRDS(cfg, f)
  cfg
}

# The analysis frame keeps user column names; build the search's Y/Event/Treat frame.
fs_frame <- function(dfe, S) {
  data.frame(id = dfe$id, Y = as.numeric(dfe[[S$outcome.name]]),
             Event = as.numeric(dfe[[S$event.name]]), Treat = as.numeric(dfe[[S$treat.name]]),
             stringsAsFactors = FALSE)
}
# Events by arm, rule label helpers
arm_events <- function(df, mem) {
  c(d0 = sum(df$Event[mem] == 1 & df$Treat[mem] == 0),
    d1 = sum(df$Event[mem] == 1 & df$Treat[mem] == 1))
}
mkey <- function(mem) paste(sort(as.integer(mem)), collapse = ",")
iv_fmt <- function(est, lo, hi) {
  if (!is.finite(est) && !is.finite(lo)) return(NA_character_)
  sprintf("%.3f (%.3f, %.3f)", exp(est), exp(lo), exp(hi))
}

cfg <- get_config()
banks <- cfg$banks
S <- cfg$settings
cat(sprintf("Case %s, step %s; n = %d; banks: %s\n", CASE, STEP, cfg$n,
            paste(vapply(banks, ncol, 1L), collapse = "/")))

# ===========================================================================
# STEP 1: current behaviour (installed mr_exp_forestsearch_ci)
# ===========================================================================
if (STEP == "1") {
  args <- c(list(df.analysis = cfg$df), S,
            list(calibration = list(outer_draws = 1000L, inner_draws = 500L, seed = cfg$seed,
                                    observed_bank = banks$observed, star = banks$star,
                                    inner = banks$inner)))
  tm <- system.time(res <- do.call(forestsearch::mr_exp_forestsearch_ci, args))[["elapsed"]]
  timing_log("step1_mr_exp_forestsearch_ci", tm)
  an <- res$analysis
  dfe <- fs_frame(an$df.est, S)
  sel <- res$members$selected
  ev <- arm_events(dfe, sel)
  mr <- an$mr_inference
  cal <- res$calibration
  ran <- !is.null(cal$fit) && !is.null(cal$winner) && !is.na(cal$winner)
  creason <- unique(stats::na.omit(res$intervals$reason[res$intervals$source == "calibration"]))
  naive <- res$intervals[res$intervals$method == "Naive unadjusted" &
                           res$intervals$target == "selected", ]
  rec <- data.frame(
    rule = paste(an$grp.consistency$out_sg$sg.harm_label, collapse = " & "),
    sg_harm = paste(an$sg.harm, collapse = " & "),
    size = length(sel), d0 = ev[["d0"]], d1 = ev[["d1"]],
    log_hr = naive$estimate, hr = exp(naive$estimate),
    n_family_native_mr = if (is.null(mr$n_family)) NA_integer_ else mr$n_family,
    calibration_ran = ran,
    calibration_reason = if (length(creason)) paste(creason, collapse = " | ") else NA_character_,
    stringsAsFactors = FALSE)
  print(rec)
  out_csv(rec, "step1_record")
  iv <- res$intervals
  if (ran) {
    sim <- fs_ff_simultaneous(res, banks$star)
    simiv <- sim$intervals
    simiv$reason <- NA_character_; simiv$source <- "fs_ff_simultaneous(result, star)"
    keep <- c("target", "method", "estimate", "lower_95", "upper_95",
              "lower_95_two_sided", "upper_95_two_sided", "reason", "source")
    iv <- rbind(res$intervals[, keep], simiv[, keep])
  }
  out_csv(iv, "step1_intervals")
  print(iv)
  saveRDS(list(res = res, record = rec, intervals = iv), scr("step1"))

  if (CASE == "2") {
    # G-data: the pilot's recorded selection for trial 20941.
    lab <- rec$rule
    ok <- grepl("{er <= 8}", lab, fixed = TRUE) && grepl("!{meno}", lab, fixed = TRUE) &&
      length(an$grp.consistency$out_sg$sg.harm_label) == 2L &&
      rec$size == 65L && rec$d0 == 18L && rec$d1 == 27L
    gate_log("G-data", ok, sprintf("selected '%s', n = %d, d0 = %d, d1 = %d (required {er <= 8} & !{meno}, 65, 18, 27)",
                                   lab, rec$size, rec$d0, rec$d1))
  }
}

# ===========================================================================
# STEP 2: the native search's inputs and the eligible family
# ===========================================================================
if (STEP == "2") {
  fnames <- names(formals(ns$search_combinations_parallel))
  cap <- new.env()
  assign(".poc_cap", cap, envir = globalenv())
  assign(".poc_fnames", fnames, envir = globalenv())
  trace("search_combinations_parallel", where = ns, print = FALSE,
        tracer = quote(assign("args", mget(.poc_fnames, envir = environment()),
                              envir = .poc_cap)))
  args <- c(list(df.analysis = cfg$df), S)
  args$mr_inference <- FALSE
  tm <- system.time(fs <- do.call(forestsearch::forestsearch, args))[["elapsed"]]
  untrace("search_combinations_parallel", where = ns)
  timing_log("step2_forestsearch_native", tm)
  a <- cap$args
  stopifnot(!is.null(a))
  dfraw <- fs$df.est
  dfe <- fs_frame(dfraw, S)
  acall <- fs$args_call_all

  checks <- list()
  # Cut columns come from covariates only.
  checks$use_lasso <- isTRUE(acall$use_lasso)
  checks$use_grf <- isTRUE(acall$use_grf)
  checks$use_dina <- isTRUE(acall$use_dina)
  # Captured vectors are the analysis frame's, same row order.
  checks$n_rows <- c(length(a$yy), nrow(dfe), nrow(a$zz))
  checks$y_same <- isTRUE(all.equal(unname(as.numeric(a$yy)), as.numeric(dfe$Y), tolerance = 0))
  checks$e_same <- identical(unname(as.numeric(a$dd)), as.numeric(dfe$Event))
  checks$t_same <- identical(unname(as.numeric(a$tt)), as.numeric(dfe$Treat))
  zcols <- colnames(a$zz)
  # The native cut matrix holds both levels of each factor q: qk.1 = (qk == 1), qk.0 = (qk == 0).
  zbase <- sub("\\.[01]$", "", zcols); zlev <- as.numeric(sub(".*\\.", "", zcols))
  checks$z_same <- all(zbase %in% names(dfraw)) &&
    identical(unname(sapply(seq_along(zcols), function(j) as.numeric(dfraw[[zbase[j]]] == zlev[j]))),
              unname(as.matrix(a$zz) * 1))
  flag <- function(x) if (is.null(x)) "absent (default)" else paste(x, collapse = "/")
  checks$recorded_use_flags <- paste(vapply(grep("^use_", names(acall), value = TRUE),
    function(nm) paste0(nm, "=", flag(acall[[nm]])), ""), collapse = "; ")
  checks$default_use_flags <- paste(vapply(grep("^use_", names(formals(forestsearch::forestsearch)), value = TRUE),
    function(nm) paste0(nm, "=", deparse(formals(forestsearch::forestsearch)[[nm]])), ""), collapse = "; ")
  checks$ids_unique <- !anyDuplicated(dfe$id)
  # Analysis data order vs. df.est order
  checks$df_est_id_order_equals_input <- identical(as.integer(dfe$id), as.integer(cfg$df$id))
  str(checks)
  orig_y <- cfg$df[[S$outcome.name]][match(dfe$id, cfg$df$id)]
  checks$y_matches_input_by_id <- isTRUE(all.equal(as.numeric(dfe$Y), as.numeric(orig_y)))
  sel_native <- which(fs$grp.consistency$sg.harm.id == 1)
  # Case 2b runs Steps 2 and 3 only: there is no Step 1 to compare with.
  s1 <- if (file.exists(scr("step1"))) readRDS(scr("step1")) else
    list(record = list(n_family_native_mr = NA_integer_))
  if (is.null(s1$res)) {
    checks$selected_equals_step1 <- TRUE
    checks$step1_comparison <- "not applicable (no Step 1 for this case)"
  } else {
    sel_step1 <- s1$res$members$selected
    same_ids1 <- identical(as.character(dfe$id), s1$res$subject_id)
    checks$selected_equals_step1 <- same_ids1 && identical(as.integer(sel_native), as.integer(sel_step1))
  }
  checks$native_selected_rule <- paste(fs$grp.consistency$out_sg$sg.harm_label, collapse = " & ")
  checks$native_selected_n <- length(sel_native)
  stopifnot(checks$y_same, checks$e_same, checks$t_same, checks$z_same, checks$ids_unique,
            checks$y_matches_input_by_id, !checks$use_lasso, !checks$use_grf, !checks$use_dina)
  if (!checks$selected_equals_step1)
    gate_log("Step2.1", FALSE, "native forestsearch(mr_inference = FALSE) selection differs from Step 1")
  out_csv(data.frame(check = names(checks), value = vapply(checks, function(x) paste(x, collapse = "/"), "")),
          "step2_input_checks")
  out_csv(data.frame(arg = c("n.min", "d0.min", "d1.min", "hr.threshold", "minp", "rmin", "maxk", "L",
                             "disable_effect_floor", "outcome_type_null", "estimator_fn_null",
                             "adjust_covariates_null", "df_clean_null",
                             "use_lasso", "use_grf", "use_dina", "hr.consistency",
                             "pconsistency.threshold", "pconsistency.digits", "sg_focus",
                             "consistency_method", "stop_threshold_null", "m1.threshold",
                             "max_subgroups_search", "use_twostage"),
                     value = c(a$n.min, a$d0.min, a$d1.min, a$hr.threshold, a$minp, a$rmin, a$maxk, a$L,
                               a$disable_effect_floor, is.null(a$outcome_type), is.null(a$estimator_fn),
                               is.null(a$adjust_covariates), is.null(a$df_clean),
                               isTRUE(acall$use_lasso), isTRUE(acall$use_grf), isTRUE(acall$use_dina),
                               acall$hr.consistency, acall$pconsistency.threshold,
                               acall$pconsistency.digits, acall$sg_focus, acall$consistency_method,
                               is.null(acall$stop_threshold), acall$m1.threshold,
                               acall$max_subgroups_search, isTRUE(acall$use_twostage))),
          "step2_captured_args")

  # Every enumeration index, native evaluation, effect floor disabled.
  ci <- a$combo_info
  tm <- system.time({
    rows <- lapply(seq_len(ci$max_count), function(kk) {
      covs.in <- ns$get_covs_in(kk, a$maxk, a$L,
                                ci$counts_1, ci$indices_1,
                                ci$counts_2, ci$indices_2,
                                ci$counts_3, ci$indices_3)
      lab <- paste(zcols[covs.in == 1], collapse = " & ")
      if (sum(covs.in) > a$maxk)
        return(list(row = data.frame(kk = kk, K = sum(covs.in), label = lab, status = NA_integer_,
                                     reason = NA_character_, n_mem = NA_integer_, n = NA_real_,
                                     E = NA_real_, d1 = NA_real_, HR = NA_real_), covs = covs.in))
      r <- ns$evaluate_combination_with_status(
        covs.in = covs.in, yy = a$yy, dd = a$dd, tt = a$tt, zz = a$zz,
        n.min = a$n.min, d0.min = a$d0.min, d1.min = a$d1.min,
        hr.threshold = a$hr.threshold, minp = a$minp, rmin = a$rmin, kk = kk,
        estimator_fn = a$estimator_fn, df_clean = a$df_clean,
        outcome_type = a$outcome_type, adjust_covariates = a$adjust_covariates,
        disable_effect_floor = TRUE)
      mem <- which(ns$get_subgroup_membership(a$zz, covs.in))
      rr <- r$result
      list(row = data.frame(kk = kk, K = sum(covs.in), label = lab, status = r$status,
                            reason = if (is.null(r$reason)) NA_character_ else r$reason,
                            n_mem = length(mem),
                            n = if (is.null(rr)) NA_real_ else rr[[3]],
                            E = if (is.null(rr)) NA_real_ else rr[[4]],
                            d1 = if (is.null(rr)) NA_real_ else rr[[5]],
                            HR = if (is.null(rr)) NA_real_ else rr[[8]]),
           covs = covs.in, mem = mem)
    })
  })[["elapsed"]]
  timing_log("step2_evaluate_all_combinations", tm)
  st <- do.call(rbind, lapply(rows, `[[`, "row"))
  st$status_native <- ifelse(!is.na(st$status) & st$status == 7L & st$HR <= a$hr.threshold, 6L, st$status)
  out_csv(st, "step2_status_by_kk")

  # Gate A: tallies
  sn <- st$status_native[!is.na(st$status_native)]
  mine <- c(n_evaluated = length(sn), n_passed_variance = sum(sn >= 1), n_passed_prevalence = sum(sn >= 2),
            n_passed_redundancy = sum(sn >= 3), n_passed_events = sum(sn >= 4),
            n_passed_sample_size = sum(sn >= 5), n_passed_cox = sum(sn >= 6), n_passed_hr = sum(sn >= 7))
  fc <- fs$find.grps$filter_counts
  nat <- vapply(names(mine), function(k) as.numeric(fc[[k]]), 1)
  tally <- data.frame(count = names(mine), replay = as.integer(mine), native = as.integer(nat))
  out_csv(tally, "gateA_tallies")
  print(tally)
  # Gate A: effect-screen survivors
  surv <- st[!is.na(st$status) & st$status == 7L & st$HR > a$hr.threshold, ]
  hs <- as.data.frame(fs$find.grps$out.found$hr.subgroups)
  m <- match(surv$kk, hs$grp)
  same_set <- nrow(surv) == nrow(hs) && !anyNA(m) && setequal(surv$kk, hs$grp)
  cmp <- data.frame(kk = surv$kk, label = surv$label, n = surv$n, n_native = hs$n[m],
                    E = surv$E, E_native = hs$E[m], d1 = surv$d1, d1_native = hs$d1[m],
                    HR = surv$HR, HR_native = hs$HR[m])
  cmp$HR_rel_diff <- abs(cmp$HR - cmp$HR_native) / abs(cmp$HR_native)
  out_csv(cmp, "gateA_survivors")
  okA <- all(tally$replay == tally$native) && same_set &&
    identical(cmp$n, cmp$n_native) && identical(cmp$E, cmp$E_native) &&
    identical(cmp$d1, cmp$d1_native) && all(cmp$HR_rel_diff <= 1e-12)
  saveRDS(list(captured = a, fs = fs, st = st, rows = rows, checks = checks, tally = tally,
               survivors = cmp), scr("step2"))

  # Diagnosis table (recorded before the gate verdict so it exists either way)
  fam9 <- st[!is.na(st$status) & st$K >= 1 & st$K <= a$maxk & st$n_mem >= a$n.min, ]
  lab_status <- c("0 variance", "1 prevalence", "2 redundancy", "3 event minima", "4 size (n <= n.min)",
                  "5 fit", "6 effect (hr <= hr.threshold)", "7 passed")
  dg <- as.data.frame(table(factor(fam9$status_native, levels = 0:7, labels = lab_status)))
  names(dg) <- c("native_status", "section9B_candidates")
  dg <- rbind(dg, data.frame(native_status = "total", section9B_candidates = nrow(fam9)))
  dg$step1_native_mr_family <- c(rep(NA, 8), s1$record$n_family_native_mr)
  out_csv(dg, "step2_diagnosis")
  print(dg)
  gate_log("A", okA, sprintf(
    "tallies %s; survivors replay %d vs native %d, same set %s; max HR rel diff %.3g",
    if (all(tally$replay == tally$native)) "all 8 equal" else "DIFFER",
    nrow(surv), nrow(hs), same_set, if (nrow(cmp)) max(cmp$HR_rel_diff, na.rm = TRUE) else NA))
}

# ===========================================================================
# STEP 3: the replay rule and its gates
# ===========================================================================
lit_rule <- function(B, se, thr, hcons, pthr, digits) {
  # B: G x D matrix of coefficients. Literal native admission, per candidate and draw.
  pc <- B
  pc[] <- pmax(0, 2 * stats::pnorm((B - log(hcons)) / se) - 1)
  adm <- exp(B) > thr & round(pc, digits) >= pthr
  adm[is.na(adm)] <- FALSE
  list(adm = adm, pc = pc)
}
native_pick <- function(b, adm, pc, K, N) {
  # Winner: first row of the native sort_subgroups(, "maxeffCons") over the admitted
  # candidates, E in enumeration order.
  if (!any(adm)) return(NA_integer_)
  g <- which(adm)
  dt <- data.table::data.table(Pcons = round(pc[g], 2), hr = exp(b[g]), N = N[g], E = NA_real_,
                               g = g, K = K[g])
  as.integer(sort_subgroups(dt, sg_focus = "maxeffCons")$g[1])
}
vec_pick <- function(B, adm, K) {
  # Vectorised: largest b among admitted, then fewer K, then first index.
  apply(rbind(B, adm), 2, function(col) {
    G <- length(col) / 2
    b <- col[seq_len(G)]; a <- col[G + seq_len(G)] == 1
    if (!any(a)) return(NA_integer_)
    g <- which(a)
    o <- order(-b[g], K[g], g)
    as.integer(g[o[1]])
  })
}

if (STEP %in% c("3", "4", "5")) {
  s2 <- readRDS(scr("step2"))
  a <- s2$captured; fs <- s2$fs; st <- s2$st; rows <- s2$rows
  dfe <- fs_frame(fs$df.est, S)
  acall <- fs$args_call_all
  thr <- a$hr.threshold; hcons <- acall$hr.consistency
  pthr <- acall$pconsistency.threshold; digits <- acall$pconsistency.digits
  p_eff <- ns$.fs_pcons_eff(pthr, digits)
  spec <- list(outcome_type = "survival", effect_measure = "HR", treat.name = "Treat",
               outcome.name = "Y", event.name = "Event", offset.name = NULL,
               adjust_covariates = NULL, adverse_outcome = TRUE)
  ids <- as.character(dfe$id)
  Erows <- which(!is.na(st$status) & st$status == 7L)
  Ecand <- stats::setNames(lapply(rows[Erows], `[[`, "mem"), st$label[Erows])
  E_kk <- st$kk[Erows]; E_K <- st$K[Erows]; E_N <- st$n[Erows]
  E_keys <- vapply(Ecand, mkey, "")
}

if (STEP == "3") {
  tm <- system.time(fit <- fs_ff_fit(dfe, Ecand, spec, include_complement = TRUE,
                                     subject_id = ids))[["elapsed"]]
  timing_log("step3_fs_ff_fit_E", tm)
  G <- length(Ecand)
  a2 <- abs(fit$beta_sub - log(st$HR[Erows]))
  cat(sprintf("Eligible family E: %d candidates\n", G))
  saveRDS(list(fit = fit), scr("step3_fit"))
  gate_log("A2", isTRUE(max(a2) <= 1e-6) && !anyNA(a2),
           sprintf("G = %d; max |beta_sub - log HR| = %.3g", G, max(a2)))

  select <- fs_ff_selector_threshold(se = fit$se_sub, c_screen = log(thr),
                                     c_cons = log(hcons), p_star = p_eff)
  # Gate B: zero perturbation
  b0 <- fit$beta_sub
  L0 <- lit_rule(matrix(b0, ncol = 1), fit$se_sub, thr, hcons, pthr, digits)
  adm0 <- L0$adm[, 1]
  w_lit <- native_pick(b0, adm0, L0$pc[, 1], E_K, E_N)
  w_sel <- select(matrix(b0, ncol = 1))
  nres <- as.data.frame(fs$grp.consistency$out_sg$result)
  nat_g <- as.integer(nres$g)
  nat_rows <- match(nat_g, st$kk)
  nat_keys <- vapply(rows[nat_rows], function(r) mkey(r$mem), "")
  lit_keys <- unique(E_keys[adm0])
  nat_win <- which(fs$grp.consistency$sg.harm.id == 1)
  b_detail <- data.frame(g_index = seq_len(G), kk = E_kk, label = names(Ecand), K = E_K, n = E_N,
                         beta = b0, se = fit$se_sub, hr = exp(b0), pcons_literal = L0$pc[, 1],
                         pcons_literal_rounded = round(L0$pc[, 1], digits),
                         admitted_literal = adm0, threshold_form = attr(select, "threshold"),
                         admitted_threshold = b0 >= attr(select, "threshold"),
                         native_passer = E_kk %in% nat_g)
  b_detail$pcons_native <- as.numeric(nres$Pcons)[match(E_kk, nat_g)]
  out_csv(b_detail, "gateB_zero_perturbation")
  only_lit <- setdiff(lit_keys, unique(nat_keys)); only_nat <- setdiff(unique(nat_keys), lit_keys)
  okB1 <- length(only_lit) == 0 && length(only_nat) == 0
  okB2 <- !is.na(w_lit) && identical(mkey(Ecand[[w_lit]]), mkey(nat_win))
  okB3 <- identical(as.integer(w_sel), as.integer(w_lit))
  saveRDS(list(select = select, w_lit = w_lit, w_sel = w_sel), scr("step3_B"))
  gate_log("B", okB1 && okB2 && okB3, sprintf(
    paste("admitted distinct memberships literal %d vs native passers %d (literal-only %d, native-only %d);",
          "literal winner kk %s '%s' vs native winner n = %d (%s); select() index %s vs literal %s"),
    length(lit_keys), length(unique(nat_keys)), length(only_lit), length(only_nat),
    E_kk[w_lit], names(Ecand)[w_lit], length(nat_win), if (okB2) "same membership" else "DIFFERENT",
    w_sel, w_lit))

  # Gate C: random perturbations
  Psi_sub <- fit$Psi[, seq_len(G), drop = FALSE]
  stopifnot(all(is.finite(Psi_sub)))
  Bst <- fit$beta_sub + crossprod(Psi_sub, banks$observed)
  tm <- system.time({
    Ls <- lit_rule(Bst, fit$se_sub, thr, hcons, pthr, digits)
    w_native <- vapply(seq_len(ncol(Bst)), function(j)
      native_pick(Bst[, j], Ls$adm[, j], Ls$pc[, j], E_K, E_N), 1L)
  })[["elapsed"]]
  timing_log("step3_gateC_literal_sort_subgroups_all_draws", tm)
  w_vec <- vec_pick(Bst, Ls$adm, E_K)
  w_thr <- select(Bst)
  same <- function(x, y) (is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & x == y)
  dis_lit_thr <- which(!same(w_native, w_thr))
  dis_vec <- which(!same(w_native, w_vec))
  draws <- data.frame(draw = seq_along(w_native), literal_sort_subgroups = w_native,
                      literal_vectorised = w_vec, threshold_select = w_thr)
  out_csv(draws, "gateC_winners_by_draw")
  n_win <- sum(!is.na(w_native)); n_other <- sum(!is.na(w_native) & w_native != w_lit)
  if (length(dis_lit_thr)) {
    # Evidence: for each disagreeing draw, the two winners' values.
    ev <- do.call(rbind, lapply(head(dis_lit_thr, 50), function(j) {
      i <- c(w_native[j], w_thr[j])
      data.frame(draw = j, which = c("literal", "threshold"), g_index = i,
                 label = names(Ecand)[i], beta = Bst[cbind(i, j)],
                 se = fit$se_sub[i], pcons = Ls$pc[cbind(i, j)],
                 threshold = attr(select, "threshold")[i])
    }))
    out_csv(ev, "gateC_disagreements")
  }
  saveRDS(list(w_native = w_native, w_thr = w_thr), scr("step3_C"))
  gate_log("C", length(dis_lit_thr) == 0 && length(dis_vec) == 0, sprintf(
    paste("5000 draws; literal (native sort_subgroups on all %d draws) vs select(): %d disagreements;",
          "vectorised vs sort_subgroups: %d; draws with a winner %d; winner other than observed %d"),
    ncol(Bst), length(dis_lit_thr), length(dis_vec), n_win, n_other))
  out_csv(data.frame(G = G, draws = ncol(Bst), draws_with_winner = n_win,
                     winner_other_than_observed = n_other, no_winner = sum(is.na(w_native)),
                     observed_winner_kk = E_kk[w_lit], observed_winner = names(Ecand)[w_lit]),
          "gateC_summary")
}

# ===========================================================================
# STEP 4: end to end on the eligible family
# ===========================================================================
if (STEP == "4") {
  fit <- readRDS(scr("step3_fit"))$fit
  select <- readRDS(scr("step3_B"))$select
  t_sel <- system.time(selected <- select(matrix(fit$beta_sub, ncol = 1)))[["elapsed"]]
  t_obs <- system.time(obs <- fs_ff_observed(fit, select, banks$observed))[["elapsed"]]
  t_cal <- system.time(cal <- fs_ff_calibrate(fit, select, banks$star, banks$inner, obs))[["elapsed"]]
  t_sim <- system.time(sim <- fs_ff_simultaneous(fit, banks$star, obs, selected))[["elapsed"]]
  t_un <- system.time(unadj <- fs_ff_unadjusted(fit, selected))[["elapsed"]]
  for (x in list(c("step4_select", t_sel), c("step4_fs_ff_observed", t_obs),
                 c("step4_fs_ff_calibrate", t_cal), c("step4_fs_ff_simultaneous", t_sim),
                 c("step4_fs_ff_unadjusted", t_un))) timing_log(x[1], as.numeric(x[2]))
  saveRDS(list(obs = obs, cal = cal, sim = sim, unadj = unadj, selected = selected), scr("step4"))
  exact <- rbind(unadj, sim$intervals, obs$intervals[obs$intervals$method == "MR-IJ normal", ],
                 cal$intervals)
  out_csv(exact, "step4_exact_intervals")
  out_csv(obs$estimates, "step4_exact_observed_estimates")
  out_csv(cal$counts, "step4_exact_calibration_counts")
  out_csv(sim$critical, "step4_exact_simultaneous_critical")

  s1 <- readRDS(scr("step1"))
  cur <- s1$intervals
  map <- c("Unadjusted" = "Naive unadjusted", "Simultaneous" = "Simultaneous",
           "MR-simultaneous" = "MR-simultaneous", "MR-IJ normal" = "Original normal MR-IJ",
           "MR-IJ calibrated" = "calibrated_ij", "MR-SE calibrated" = "calibrated_ordinary")
  tab <- do.call(rbind, lapply(c("selected", "complement"), function(tg) {
    do.call(rbind, lapply(names(map), function(p) {
      cr <- cur[cur$target == tg & cur$method == map[[p]], , drop = FALSE]
      er <- exact[exact$target == tg & exact$method == p, , drop = FALSE]
      ccell <- if (nrow(cr) == 1L && is.finite(cr$lower_95_two_sided) && is.finite(cr$upper_95_two_sided))
        iv_fmt(cr$estimate, cr$lower_95_two_sided, cr$upper_95_two_sided) else
          paste0("unavailable: ", if (nrow(cr) == 1L && !is.na(cr$reason)) cr$reason else
            if (nrow(cr) == 0L) "the current route reports no such row (calibration did not run)" else "no finite limits")
      ecell <- if (nrow(er) == 1L) iv_fmt(er$estimate, er$lower_95_two_sided, er$upper_95_two_sided) else "missing"
      data.frame(target = tg, procedure = p, current_route = ccell, exact_route = ecell,
                 stringsAsFactors = FALSE)
    }))
  }))
  out_csv(tab, "step4_comparison")
  print(tab, right = FALSE)
  print(obs$estimates); print(cal$counts)
}

# ===========================================================================
# STEP 5: the current family on the same footing
# ===========================================================================
if (STEP == "5") {
  fam_rows <- which(!is.na(st$status) & st$K >= 1 & st$K <= a$maxk & st$n_mem >= a$n.min)
  F9 <- stats::setNames(lapply(rows[fam_rows], `[[`, "mem"), st$label[fam_rows])
  tm <- system.time(fit9 <- fs_ff_fit(dfe, F9, spec, include_complement = FALSE,
                                      subject_id = ids))[["elapsed"]]
  timing_log("step5_fs_ff_fit_section9B", tm)
  sel9 <- fs_ff_selector_threshold(se = fit9$se_sub, c_screen = log(thr), c_cons = log(hcons),
                                   p_star = p_eff)
  w0 <- sel9(matrix(fit9$beta_sub, ncol = 1))
  r0 <- fam_rows[w0]
  mem0 <- F9[[w0]]
  ev <- arm_events(dfe, mem0)
  z <- data.frame(family_size = length(F9), fitted = sum(is.finite(fit9$beta_sub)),
                  winner_kk = st$kk[r0], rule = names(F9)[w0], size = length(mem0),
                  d0 = ev[["d0"]], d1 = ev[["d1"]], hr = exp(fit9$beta_sub[w0]),
                  native_status = st$status_native[r0],
                  native_status_floor_disabled = st$status[r0],
                  native_reason = st$reason[r0],
                  in_E_by_membership = mkey(mem0) %in% E_keys,
                  stringsAsFactors = FALSE)
  Psi9 <- fit9$Psi[, seq_along(F9), drop = FALSE]
  Psi9[!is.finite(Psi9)] <- 0
  B9 <- fit9$beta_sub + crossprod(Psi9, banks$observed)
  w9 <- sel9(B9)
  keys9 <- vapply(F9, mkey, "")
  inE <- !is.na(w9) & keys9[ifelse(is.na(w9), 1L, w9)] %in% E_keys
  z$draws_with_winner <- sum(!is.na(w9))
  z$share_winner_not_in_E <- mean(!is.na(w9) & !inE)
  z$share_winner_not_in_E_among_winners <- sum(!is.na(w9) & !inE) / sum(!is.na(w9))
  tabw <- as.data.frame(table(status = st$status_native[fam_rows][w9[!is.na(w9)]]))
  out_csv(z, "step5_current_family")
  out_csv(tabw, "step5_draw_winners_by_native_status")
  print(z); print(tabw)
}
