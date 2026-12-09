# Shared harness for the forest-search CI stress test
# (dev/tasks/TASK_fs_forest_ci_stress_v03.md).
#
# Sourced by the block scripts. Loads ONLY the installed build under test
# (~/R/fs-mr-dev/44a7c2c40f02, read-only) and provides:
#   * the data, settings, trial generation and bank construction of the proof of
#     concept / the replay fix's verify.R (copied, parametrised for n and
#     censoring where Block B needs it);
#   * analyze(): one analysis through the route with checks K1-K5 and the
#     per-analysis records (family, status counts, winner, duplicate removal,
#     timings);
#   * stage_only(): the family-and-assertion stage without calibration (verify.R's
#     scoped copy), for Block C.
# Nothing here changes the namespace, the closure or the library.

LIB <- path.expand("~/R/fs-mr-dev/44a7c2c40f02")
SHA <- "44a7c2c40f028534612192c371400cc0eb617ab6"
ROOT <- "/home/larryleon/Documents/GitHub/forestsearch"
HERE <- file.path(ROOT, "development_experimental/forest_ci_stress_2026-12-08")
POOLS <- "/home/larryleon/Documents/GitHub/fs-post-selection/manuscript_rev2/analyses/gbsg_table3_S7_S9_2026-12-07_v01/results/pools"

infra_fail <- function(...) {
  msg <- paste0(...)
  cat("INFRASTRUCTURE FAILURE: ", msg, "\n", sep = "")
  writeLines(msg, file.path(HERE, "INFRASTRUCTURE_FAILURE.txt"))
  quit(save = "no", status = 9)
}
if (!dir.exists(LIB)) infra_fail("library missing: ", LIB)
.desc <- read.dcf(file.path(LIB, "forestsearch", "DESCRIPTION"))
if (!identical(unname(.desc[1, "RemoteSha"]), SHA)) infra_fail("library has the wrong commit")
Sys.setenv(R_LIBS = LIB, OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
.libPaths(c(LIB, .libPaths()))
suppressPackageStartupMessages(library(forestsearch, lib.loc = LIB))
if (!startsWith(normalizePath(find.package("forestsearch")), LIB)) infra_fail("forestsearch not loaded from LIB")
suppressPackageStartupMessages(library(data.table))
data.table::setDTthreads(1L)
ns <- asNamespace("forestsearch")
E <- environment(mr_exp_forestsearch_ci)
SEQ <- list(plan = "sequential", workers = 1L, show_message = FALSE)
DRAWS <- c(observed = 5000L, star = 1000L, inner = 500L)

same_na <- function(x, y) (is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & x == y)
`%||%` <- function(a, b) if (is.null(a)) b else a

# ---------------------------------------------------------------------------
# From the proof of concept / verify.R (unchanged except the n and censoring
# parameters of make_trial()).
# ---------------------------------------------------------------------------
make_banks <- function(seed, n, draws = DRAWS) {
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

gbsg_data <- function() {
  df <- survival::gbsg
  transform(df, id = seq_len(nrow(df)), time_months = rfstime / 30.4375,
            grade3 = ifelse(grade == "3", 1, 0))
}
gbsg_case <- function(...) {
  seed <- 8316951L
  S <- utils::modifyList(forest_settings(seed), list(...), keep.null = TRUE)
  list(df = gbsg_data(), seed = seed, settings = S, bank_seed = 8316951L, n = 686L)
}

read_dgm <- function(setting) {
  f <- file.path(POOLS, paste0(setting, "_dgm_v01.rds"))
  if (!file.exists(f)) infra_fail("pool file not found: ", f)
  readRDS(f)
}
CENS_BASE <- log(1.5)
make_trial <- function(dgm, id, n = 500L, cens = CENS_BASE) {
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  d <- simulate_from_dgm(dgm, n = n, analysis_time = 84, cens_adjust = cens,
                         seed = 2026120700L + id)
  d$grade3 <- as.integer(d$grade == 3)
  observed <- d[, c("id", "y_sim", "event_sim", "treat_sim",
                    "er", "age", "meno", "pgr", "nodes", "size", "grade3")]
  rownames(observed) <- NULL
  observed
}
trial_case <- function(dgm, id, thr = 1, hcons = 1, n = 500L, cens = CENS_BASE, ...) {
  seed <- 1026120700L + as.integer(id)
  settings <- forest_settings(seed)
  settings$outcome.name <- "y_sim"
  settings$event.name <- "event_sim"
  settings$treat.name <- "treat_sim"
  settings$hr.threshold <- thr
  settings$hr.consistency <- hcons
  settings <- utils::modifyList(settings, list(...), keep.null = TRUE)
  list(df = make_trial(dgm, id, n, cens), seed = seed, settings = settings, bank_seed = seed,
       n = as.integer(n))
}

route_options <- function(S) S[setdiff(names(S), c("mr_inference", "mr_inference_args", "parallel_args"))]
route_mr_args <- function(S, draws) {
  a <- S$mr_inference_args[c("multiplier", "draws", "seed", "include_complement")]
  a$draws <- as.integer(draws)
  a
}
run_route <- function(cs, banks, parallel_args = SEQ) {
  S <- cs$settings
  do.call(mr_exp_forestsearch_ci, c(list(cs$df), route_options(S), list(
    mr_inference_args = route_mr_args(S, ncol(banks$observed)),
    calibration = list(outer_draws = ncol(banks$star), inner_draws = ncol(banks$inner),
                       seed = cs$seed, observed_bank = banks$observed, star = banks$star,
                       inner = banks$inner),
    parallel_args = parallel_args)))
}

# The six procedures for both targets (verify.R's six_procedures(), plus the
# scale column for K5).
six_procedures <- function(res, star) {
  iv <- res$intervals
  map <- c("Naive unadjusted" = "Unadjusted", "Original normal MR-IJ" = "MR-IJ normal",
           "calibrated_ij" = "MR-IJ calibrated", "calibrated_ordinary" = "MR-SE calibrated")
  a <- data.frame(target = iv$target, method = unname(map[iv$method]), estimate = iv$estimate,
                  scale = NA_real_, lower_95 = iv$lower_95, upper_95 = iv$upper_95,
                  lower_95_two_sided = iv$lower_95_two_sided,
                  upper_95_two_sided = iv$upper_95_two_sided, reason = iv$reason,
                  stringsAsFactors = FALSE)
  b <- NULL
  if (!is.null(res$calibration$fit) && isTRUE(!is.na(res$calibration$winner)) &&
      !is.null(res$calibration$states)) {
    sim <- fs_ff_simultaneous(res, star)$intervals
    b <- data.frame(target = sim$target, method = sim$method, estimate = sim$estimate,
                    scale = sim$scale, lower_95 = sim$lower_95, upper_95 = sim$upper_95,
                    lower_95_two_sided = sim$lower_95_two_sided,
                    upper_95_two_sided = sim$upper_95_two_sided, reason = NA_character_,
                    stringsAsFactors = FALSE)
    # Scales of the route's rows: ordinary and IJ from the observed estimates.
    est <- res$calibration$observed$estimates
    sc <- function(tg, m) {
      e <- est[est$target == tg, ]
      if (m %in% c("Unadjusted", "MR-SE calibrated")) e$ordinary_se else e$ij_se
    }
    a$scale <- mapply(sc, a$target, a$method)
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

human_label <- function(label, confs) {
  if (is.na(label) || !nzchar(label)) return(NA_character_)
  paste(vapply(strsplit(label, " & ", fixed = TRUE)[[1]],
               function(q) tryCatch(ns$FS_labels(q, confs), error = function(e) q), ""),
        collapse = " & ")
}

err_kind <- function(e) {
  cl <- class(e)
  if ("mr_exp_forest_refusal" %in% cl) "refusal"
  else if ("mr_exp_forest_mismatch" %in% cl) "mismatch"
  else if ("mr_exp_forest_unreplayable" %in% cl) "unreplayable"
  # The native search's own named refusal of hr.consistency > hr.threshold
  # (R/forestsearch_main.R): a named refusal of an unsupported setting.
  else if (grepl("not allowed for FS: hr.consistency", conditionMessage(e), fixed = TRUE)) "native_refusal"
  else "error"
}

# K3 and duplicate-removal records on a fitted family. `xi_seed` fixes the
# perturbation bank (L'Ecuyer-CMRG); states = beta + crossprod(Psi, xi).
k3_check <- function(fit, P, h0, n_states, xi_seed, n) {
  G <- P$G
  zero <- matrix(fit$beta_sub, ncol = 1L)
  sel <- E$mr_exp_exact_selector(P)
  w_zero_sel <- sel(zero)
  w_zero_lit <- E$mr_exp_exact_literal(P, fit$beta_sub)
  z_ok <- same_na(w_zero_sel, h0) && same_na(w_zero_lit, h0)
  P0 <- P; P0$pair_i <- integer(); P0$pair_j <- integer()
  d0 <- E$mr_exp_exact_rule(zero, P, detail = TRUE)
  zero_dup_acted <- sum(d0$removed) > 0L
  zero_dup_changed <- !same_na(d0$winner, E$mr_exp_exact_rule(zero, P0))
  out <- list(zero_selector = w_zero_sel, zero_literal = w_zero_lit, zero_agree = z_ok,
              zero_dup_acted = zero_dup_acted, zero_dup_changed = zero_dup_changed,
              states = 0L, states_disagree = 0L, states_with_winner = NA_integer_,
              states_dup_acted = NA_integer_, states_dup_changed = NA_integer_,
              disagree_first = NA_integer_, secs_selector = NA_real_, secs_literal = NA_real_,
              dup_pairs = length(P$pair_i), states_nlt10_acted = NA_integer_,
              states_gate_closed = NA_integer_, states_gate_changed = NA_integer_,
              states_refilter_changed = NA_integer_,
              zero_gate_changed = !same_na(d0$winner, E$mr_exp_exact_rule(zero, `[[<-`(P, "gate_threshold", -Inf))),
              zero_refilter_changed = !same_na(d0$winner, E$mr_exp_exact_rule(zero, `[[<-`(P, "hr_threshold_consistency", -Inf))))
  if (n_states > 0L) {
    old <- RNGkind(); on.exit(RNGkind(old[1], old[2], old[3]), add = TRUE)
    RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
    set.seed(xi_seed)
    xi <- matrix(stats::rnorm(n * n_states), n)
    states <- fit$beta_sub + crossprod(fit$Psi[, seq_len(G), drop = FALSE], xi)
    ts <- system.time(w <- sel(states))[["elapsed"]]
    tl <- system.time(wl <- vapply(seq_len(ncol(states)),
                                   function(j) E$mr_exp_exact_literal(P, states[, j]), 1L))[["elapsed"]]
    d <- E$mr_exp_exact_rule(states, P, detail = TRUE)
    w0 <- E$mr_exp_exact_rule(states, P0)
    dis <- which(!same_na(w, wl))
    out$states <- ncol(states)
    out$states_disagree <- length(dis)
    out$disagree_first <- if (length(dis)) dis[1L] else NA_integer_
    out$states_with_winner <- sum(!is.na(w))
    out$states_dup_acted <- sum(colSums(d$removed) > 0L)
    out$states_dup_changed <- sum(!same_na(w, w0))
    # N.x < 10 acting, and the has_subgroups gate / inclusive re-filter
    # changing the winner (rule with the step switched off).
    out$states_nlt10_acted <- sum(colSums(d$pool & !d$removed & d$consistency & !P$nmask) > 0L)
    Pg <- P; Pg$gate_threshold <- -Inf
    Pr <- P; Pr$hr_threshold_consistency <- -Inf
    out$states_gate_closed <- sum(!d$gate)
    out$states_gate_changed <- sum(!same_na(w, E$mr_exp_exact_rule(states, Pg)))
    out$states_refilter_changed <- sum(!same_na(w, E$mr_exp_exact_rule(states, Pr)))
    out$secs_selector <- ts
    out$secs_literal <- tl
  }
  out
}

# ---------------------------------------------------------------------------
# One analysis: the full route (calibration runs only when a subgroup is
# identified), then K1-K5 and the records. Returns list(row, intervals, res).
#   full = FALSE: the family-and-assertion stage only (Block C).
# ---------------------------------------------------------------------------
stage_only <- function(cs, observed_draws = 2L, parallel_args = SEQ) {
  stage <- E$mr_exp_exact_forest_ci
  scope <- new.env(parent = E)
  scope$make_banks <- function(...) {
    fr <- parent.frame()
    stop(structure(class = c("stress_stage_done", "condition"),
                   list(message = "assertions passed", call = NULL, frame = fr)))
  }
  environment(stage) <- scope
  S <- cs$settings
  tryCatch({
    base <- stage(cs$df, route_options(S), route_mr_args(S, observed_draws), list(), parallel_args)
    list(identified = FALSE, res = base)
  }, stress_stage_done = function(cnd) {
    fr <- cnd$frame
    list(identified = TRUE, fit = fr$fit, P = fr$P, select = fr$select, h0 = fr$h0,
         family = fr$family_info, candidates = fr$candidates, analysis = fr$analysis)
  })
}

analyze <- function(cs, key, n_states, xi_seed, full = TRUE, banks = NULL,
                    parallel_args = SEQ, keep_res = FALSE) {
  row <- list(key = key, error_kind = NA_character_, error_class = NA_character_,
              error = NA_character_)
  ivs <- NULL; res <- NULL
  t0 <- proc.time()[[3]]
  r <- tryCatch({
    if (full) {
      if (is.null(banks)) banks <- make_banks(cs$bank_seed, nrow(cs$df))
      res <- suppressMessages(suppressWarnings(run_route(cs, banks, parallel_args)))
      cal <- res$calibration
      fam <- cal$family
      fit <- cal$fit
      P <- if (!is.null(cal$selector)) environment(cal$selector)$P else NULL
      h0 <- if (is.null(cal$winner)) NA_integer_ else cal$winner
      identified <- isTRUE(!is.na(h0))
      analysis <- res$analysis
      candidates_names <- if (!is.null(fit)) fit$labels else NULL
    } else {
      s <- suppressMessages(suppressWarnings(stage_only(cs, parallel_args = parallel_args)))
      identified <- s$identified
      if (identified) {
        fam <- s$family; fit <- s$fit; P <- s$P; h0 <- s$h0; analysis <- s$analysis
      } else {
        res <- s$res; cal <- res$calibration; fam <- cal$family; fit <- cal$fit
        P <- if (!is.null(cal$selector)) environment(cal$selector)$P else NULL
        h0 <- NA_integer_; analysis <- res$analysis
      }
    }
    t_route <- proc.time()[[3]] - t0
    st <- fam$status
    dg <- fam$diagnosis
    out <- list(
      identified = identified,
      family = fam$family_size, size_only_family = fam$size_only_family_size,
      assert_A = fam$assertions$A %||% (if (fam$family_size == 0L) "passed (empty family)" else "passed (no winner)"),
      assert_B = fam$assertions$B %||% NA_character_,
      n_lt_10_can_act = fam$n_lt_10_can_act,
      m1_acts = fam$m1_threshold_acts, m1_removed = length(fam$m1_removed),
      status_counts = paste(dg$all_enumerated, collapse = "/"),
      winner = if (identified) human_label(st$label[P$kk[h0]], analysis$confounders.evaluated) else NA_character_,
      winner_K = if (identified) P$K[h0] else NA_real_,
      winner_size = if (identified) P$n[h0] else NA_real_,
      native_size = sum(analysis$grp.consistency$sg.harm.id == 1L, na.rm = TRUE),
      search_minutes = as.numeric(analysis$minutes_all %||% NA_real_),
      secs_route = t_route)
    # N.x < 10 acting: candidates the nmask removes among those otherwise admitted
    # at zero perturbation.
    if (!is.null(P)) {
      d0 <- E$mr_exp_exact_rule(matrix(fit$beta_sub, ncol = 1L), P, detail = TRUE)
      pre <- d0$pool & !d0$removed & d0$consistency
      out$nlt10_removed_zero <- sum(pre[, 1] & !P$nmask)
      out$gate_closed_zero <- !d0$gate[1]
      out$refilter_removed_zero <- sum(d0$screen[, 1] & !d0$pool[, 1] & d0$gate[1])
      out$screen_zero <- sum(d0$screen[, 1])
      out$admitted_zero <- sum(d0$admitted[, 1])
    }
    # K3 on every fitted family (identified or not): selector vs literal.
    if (!is.null(P) && !is.null(fit)) {
      k3 <- k3_check(fit, P, h0, n_states, xi_seed, nrow(fit$Psi))
      out[paste0("k3_", names(k3))] <- k3
    }
    # K4 / K5 on full analyses.
    if (full) {
      calibrated <- identified && !is.null(res$calibration$states)
      six <- six_procedures(res, banks$star)
      out$calibrated <- calibrated
      out$rows <- nrow(six)
      out$rows_available <- sum(six$available)
      un <- six[!six$available, ]
      out$k4_ok <- if (calibrated) nrow(six) == 12L && all(six$available) else
        all(!is.na(un$reason) & nzchar(un$reason))
      out$unavailable_reasons <- paste(unique(un$reason), collapse = " | ")
      av <- six[six$available, ]
      fin <- is.finite(av$lower_95_two_sided) & is.finite(av$upper_95_two_sided) & is.finite(av$estimate)
      ord2 <- av$lower_95_two_sided <= av$estimate & av$estimate <= av$upper_95_two_sided
      ord1 <- (is.na(av$lower_95) | av$lower_95 <= av$estimate) & (is.na(av$upper_95) | av$estimate <= av$upper_95)
      one_fin <- (is.na(av$lower_95) | is.finite(av$lower_95)) & (is.na(av$upper_95) | is.finite(av$upper_95))
      sc_ok <- is.na(av$scale) | (is.finite(av$scale) & av$scale > 0)
      if (calibrated) sc_ok <- sc_ok & is.finite(av$scale)
      bad <- !(fin & ord2 & ord1 & one_fin & sc_ok)
      out$k5_ok <- !any(bad %in% TRUE)
      out$k5_bad <- if (any(bad %in% TRUE)) paste(paste(av$target, av$method)[bad %in% TRUE], collapse = "; ") else NA_character_
      ivs <- six
      if (calibrated) out$secs_calibrate_est <- t_route - 60 * out$search_minutes
    }
    out
  }, error = function(e) e)
  if (inherits(r, "error")) {
    row$error_kind <- err_kind(r)
    row$error_class <- paste(class(r), collapse = "/")
    row$error <- conditionMessage(r)
    row$secs_total <- proc.time()[[3]] - t0
    for (nm in ROW_FIELDS) if (is.null(row[[nm]])) row[[nm]] <- NA
    row$finding <- finding_of(row)
    return(list(row = as.data.frame(row, stringsAsFactors = FALSE), intervals = NULL, res = NULL))
  }
  row <- c(row, r)
  row$secs_total <- proc.time()[[3]] - t0
  row <- lapply(row, function(v) if (is.null(v) || length(v) == 0L) NA else if (length(v) > 1L) paste(v, collapse = "/") else v)
  df <- as.data.frame(row, stringsAsFactors = FALSE)
  # Findings for this analysis.
  df$finding <- finding_of(df)
  list(row = df, intervals = if (!is.null(ivs)) cbind(key = key, ivs) else NULL,
       res = if (keep_res) res else NULL)
}

ROW_FIELDS <- c("identified", "family", "size_only_family", "assert_A", "assert_B", "n_lt_10_can_act",
                "m1_acts", "m1_removed", "status_counts", "winner", "winner_K", "winner_size", "native_size",
                "search_minutes", "secs_route", "nlt10_removed_zero", "gate_closed_zero", "refilter_removed_zero",
                "screen_zero", "admitted_zero", "calibrated", "rows", "rows_available", "k4_ok",
                "unavailable_reasons", "k5_ok", "k5_bad", "k3_zero_agree", "k3_states", "k3_states_disagree",
                "k3_zero_dup_acted", "k3_states_dup_acted", "k3_states_dup_changed", "k3_states_nlt10_acted",
                "k3_dup_pairs")
# The findings of one analysis row (NA when none).
finding_of <- function(r) {
  f <- character()
  g <- function(x) if (is.null(x) || length(x) == 0L) NA else x
  if (!is.na(g(r$error_kind)) && !(r$error_kind %in% c("refusal", "native_refusal")))
    f <- c(f, paste0("K1/K2 ", r$error_kind))
  if (isFALSE(g(r$k3_zero_agree))) f <- c(f, "K3 zero-state disagreement")
  if (isTRUE(g(r$k3_states_disagree) > 0)) f <- c(f, "K3 perturbed-state disagreement")
  if (isFALSE(g(r$k4_ok))) f <- c(f, "K4 availability")
  if (isFALSE(g(r$k5_ok))) f <- c(f, "K5 sanity")
  if (length(f)) paste(f, collapse = "; ") else NA_character_
}

# Incremental saving: one RDS per analysis under results/<block>/rows/.
row_path <- function(block, key) file.path(HERE, "results", block, "rows", paste0(gsub("[^A-Za-z0-9_.-]", "_", key), ".rds"))
save_one <- function(block, key, x) {
  p <- row_path(block, key)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  saveRDS(x[c("row", "intervals")], p)
}
done_keys <- function(block) {
  d <- file.path(HERE, "results", block, "rows")
  if (!dir.exists(d)) return(character())
  sub("\\.rds$", "", list.files(d, pattern = "\\.rds$"))
}
collect <- function(block) {
  d <- file.path(HERE, "results", block, "rows")
  fs <- list.files(d, pattern = "\\.rds$", full.names = TRUE)
  xs <- lapply(fs, readRDS)
  list(rows = data.table::rbindlist(lapply(xs, `[[`, "row"), fill = TRUE),
       intervals = data.table::rbindlist(lapply(xs, `[[`, "intervals"), fill = TRUE))
}

# Run a task list with mclapply, saving each analysis as it finishes. Each task
# is list(key=, fun=function() analyze(...), meta=list()). Stops launching new
# tasks after `deadline` (POSIXct). Early-stop rule: if more than 10% of the
# block's planned analyses have findings, stop launching.
run_tasks <- function(block, tasks, workers, deadline, planned = length(tasks)) {
  done <- done_keys(block)
  todo <- Filter(function(t) !(gsub("[^A-Za-z0-9_.-]", "_", t$key) %in% done), tasks)
  flag <- file.path(HERE, "results", block, "STOP_EARLY")
  dir.create(dirname(flag), recursive = TRUE, showWarnings = FALSE)
  cat(sprintf("[%s] %s: %d tasks, %d already done, %d workers\n", format(Sys.time()), block,
              length(tasks), length(tasks) - length(todo), workers))
  one <- function(t) {
    if (Sys.time() > deadline) return(invisible("deadline"))
    if (file.exists(flag)) return(invisible("stopped"))
    x <- tryCatch(t$fun(), error = function(e)
      list(row = data.frame(key = t$key, error_kind = "harness", error_class = paste(class(e), collapse = "/"),
                            error = conditionMessage(e), stringsAsFactors = FALSE), intervals = NULL))
    for (m in names(t$meta)) x$row[[m]] <- t$meta[[m]]
    if (!is.null(x$intervals)) for (m in names(t$meta)) x$intervals[[m]] <- t$meta[[m]]
    save_one(block, t$key, x)
    # Early-stop check: one marker file per analysis with a finding.
    if (!is.null(x$row$finding) && !is.na(x$row$finding[1])) {
      fd <- file.path(HERE, "results", block, "findings")
      dir.create(fd, showWarnings = FALSE)
      writeLines(x$row$finding[1], file.path(fd, gsub("[^A-Za-z0-9_.-]", "_", t$key)))
      if (length(list.files(fd)) > 0.10 * planned) file.create(flag)
    }
    invisible("ok")
  }
  parallel::mclapply(todo, one, mc.cores = workers, mc.preschedule = FALSE)
  invisible(collect(block))
}
