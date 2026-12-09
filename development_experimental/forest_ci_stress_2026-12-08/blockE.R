# Block E: constructed edge cases. Usage (repository root):
#   Rscript development_experimental/forest_ci_stress_2026-12-08/blockE.R <deadline-epoch>
# Expected behaviour for each case is written to results/E/expected.csv BEFORE
# any case runs; derived from the installed source (inst/mr-exp/mr_exp_forest_exact.R,
# R/subgroup_search.R, inst/mr-exp/mr_exp_mr_calibration.R).
source("development_experimental/forest_ci_stress_2026-12-08/common.R")
argv <- commandArgs(trailingOnly = TRUE)
DEADLINE <- if (length(argv)) as.POSIXct(as.numeric(argv[1]), origin = "1970-01-01") else Sys.time() + 3600
OUT <- file.path(HERE, "results", "E")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Expected behaviour, from the source.
# ---------------------------------------------------------------------------
EXPECTED <- data.frame(case = c("E1", "E2", "E3", "E4", "E5", "E6", "E7", "E8", "E9", "E10a", "E10b", "E11", "E12", "E13"),
expected = c(
"No consistency passer: mr_exp_exact_forest_ci() returns at `is.na(h0)` (or `!G`) with 8 rows, all unavailable, reason 'The native search selected no subgroup.'; no calibration; assertions A and B pass (B checks the replay also selects nothing). E1a GBSG hr.threshold = hr.consistency = 3 (few or no screen survivors, none consistent). E1b constructed null data. E1c GBSG pconsistency.threshold = 1. E1d GBSG hr.consistency = 50 > hr.threshold: forestsearch() stops natively with the named error 'c2 > c1 not allowed for FS' (R/forestsearch_main.R:141), so a closed gate cannot be reached through the native search; recorded as a native named refusal.",
"Exactly one admitted candidate at zero perturbation: Assertion B matches it to the single native passer; winner = that candidate; calibration runs; 12 of 12 rows available.",
"A duplicated binary covariate (grade3b = grade3): the pairs grade3 / grade3b give identical memberships and identical fixed columns, so near-duplicate removal keeps the first in (-HR, K, enumeration) order at every state; grade3 & grade3b is status 2 (redundancy, 0 removed <= rmin). The winner's membership equals the GBSG Table 4 winner ({er <= 0} & {size <= 35}, 61); assertions pass; K3 agrees.",
"Two disjoint blocks with replicated (time, event, treatment) rows: different memberships with identical K, n, E, d1, m1, m0 and HR/L/U, so their keys coincide at zero perturbation and the removal acts there (keeps the first, enumeration order). At perturbed states keys differ (different subjects' multipliers) except by chance. Assertions pass; K3 agrees at zero and perturbed states.",
"Exact ties: (a) duplicated column (E3) gives identical perturbed coefficients at every state; (b) on the E4 family, states with the replica coordinate set exactly equal to its original are passed to the selector and to the literal pipeline: both must pick the same candidate (the earlier one; the pair is removed as near-duplicates when keys coincide).",
"Native boundaries (R/subgroup_search.R): size n.min -> status 4 (nx <= n.min), n.min + 1 -> passes size; control events d0.min - 1 -> status 3, d0.min -> passes; same for treated d1; a second factor removing rmin subjects -> status 2 (nx.last - nx.this <= rmin), rmin + 1 -> not 2; prevalence below minp -> status 1, at minp -> passes (colMeans >= minp); run with minp = 18/686, so a 17-subject block is status 1 and an 18-subject block passes prevalence and then fails event minima (status 3, it cannot hold 10 events per arm). Assertions A and B pass on the GBSG data with the added boundary columns.",
"Data forms. Factor, integer and logical covariates; integer and numeric treatment; non-sequential and character IDs; rows sorted by time: run, assertions pass, and the winner's membership (mapped by ID) equals the base GBSG run's. Missing covariate values: the route has no NA handling of its own; the outcome depends on the native data preparation -- either an unnamed native error, or the alignment check (mr_exp_forest_mismatch) if rows are dropped; neither is a named refusal (a finding unless the native search refuses by name). Duplicated IDs: the alignment check stops with 'subject identifiers are not unique' (class mr_exp_forest_mismatch).",
"Banks: minimum sizes observed 2, outer 20, inner 2 run (bank_size minimums 2/20/2). Observed bank with row names in the wrong subject order: error 'observed_bank row names differ from the analysis subject order'; same for outer/inner ('... row names differ from the native analysis subject order'). A non-finite entry: error from mr_exp_mr_calibration_validate_bank() ('must be a finite numeric matrix').",
"Every refused setting gives an error of class mr_exp_forest_refusal naming it (mr_exp_exact_check_args() order: sg_focus, consistency_method, outcome_type, effect_measure, use_lasso/use_grf/use_dina, grf_res/grf_cuts/dina_res/dina_cuts, max_subgroups_search, stop_threshold, adjust_covariates, mr_inference, mr_inference_args names, multiplier, include_complement, seed). In a pair the first refused setting in that order is named. m1.threshold with pconsistency.threshold <= 0 is refused after the search when the filter removes candidates.",
"A family coordinate with a non-finite fit stops with mr_exp_forest_unreplayable. Status-7 candidates pass the native coxph() fit and fs_ff_fit() uses the same Cox route, so a status-7 candidate with a non-finite coefficient is not expected to be constructible; attempted with a monotone-likelihood block (all treated events before any control event in the block).",
"Status 5 by the existence rule: with d1.min = 0 a candidate whose treated arm has no events is status 5 with the floor off and natively (the existence check precedes the effect screen). It is not in the family; tallies match filter_counts; Assertion A passes.",
"(a) no control-arm events outside block h; (b) no treated-arm events outside h, so h (harm) is selected and its complement has no treated events. Selected subgroup whose complement lacks events in one arm: the complement fit is non-finite or degenerate. The route reports the complement rows with the reason 'The complement of the selected subgroup has no fitted coordinate.' when beta_comp is non-finite; otherwise records what happens.",
"N.x < 10 acts only when n.min < 9: with n.min = 5 a candidate of size 8 or 9 that passes everything else is skipped by the native consistency loop (found$n < 10) and by the replay nmask. K2 and K3 hold; nlt10 removals are counted at zero and perturbed states.",
"With pconsistency.threshold > 0, a passer needs round(2 Phi((b - log hcons)/se) - 1, digits) >= pthr > 0, hence b > log(hr.consistency): any passer opens the has_subgroups gate itself, and the inclusive re-filter (HR >= hr.threshold) never binds after the strict screen (HR > hr.threshold) when both stages receive the same hr.threshold. Expected: neither changes a winner in Block A; counted per state."),
stringsAsFactors = FALSE)
utils::write.csv(EXPECTED, file.path(OUT, "expected.csv"), row.names = FALSE)
cat("Expected behaviour written before any case runs.\n")

# ---------------------------------------------------------------------------
# Constructed-data helpers.
# ---------------------------------------------------------------------------
c_settings <- function(covs, seed = 20261208L, ...) {
  S <- forest_settings(seed)
  S <- utils::modifyList(S, list(outcome.name = "time", event.name = "ev", treat.name = "tr",
                                 id.name = "id", confounders.name = covs,
                                 conf.cont_jcuts = NULL, conf_force = NULL,
                                 use_grf = FALSE, use_lasso = FALSE), keep.null = TRUE)
  utils::modifyList(S, list(...), keep.null = TRUE)
}
c_case <- function(d, covs, ...) list(df = d, seed = 20261208L, settings = c_settings(covs, ...),
                                      bank_seed = 20261208L, n = nrow(d))
blk <- function(n, i) as.integer(seq_len(n) %in% i)
res_of <- function(cs, banks = NULL) {
  if (is.null(banks)) banks <- make_banks(cs$bank_seed, nrow(cs$df))
  tryCatch(suppressMessages(suppressWarnings(run_route(cs, banks))), error = function(e) e)
}
ROWS <- list()
add <- function(case, variant, observed, pass, a = NULL) {
  r <- data.frame(case = case, variant = variant, observed = observed, verdict = if (isTRUE(pass)) "PASS" else "FINDING",
                  stringsAsFactors = FALSE)
  if (!is.null(a)) r <- cbind(r, a$row[, intersect(c("identified", "family", "assert_A", "assert_B", "winner", "winner_size",
                                                     "admitted_zero", "k3_zero_agree", "k3_states", "k3_states_disagree",
                                                     "k3_zero_dup_acted", "k3_states_dup_acted", "k3_states_dup_changed",
                                                     "rows_available", "k4_ok", "k5_ok", "error_kind", "error", "secs_total"),
                                                   names(a$row)), drop = FALSE])
  saveRDS(r, file.path(OUT, "rows", paste0(case, "_", gsub("[^A-Za-z0-9]", "_", variant), ".rds")))
  r
}
dir.create(file.path(OUT, "rows"), showWarnings = FALSE)
NS <- 5000L
ok_run <- function(a) is.na(a$row$error_kind) && isTRUE(a$row$assert_A == "passed" || grepl("^passed", a$row$assert_A)) &&
  is.na(a$row$finding)

cases <- list()

# E1 -------------------------------------------------------------------------
cases$E1 <- function() {
  out <- list()
  a <- analyze(gbsg_case(hr.threshold = 3, hr.consistency = 3), "E1a", NS, 2026120801L)
  out[[1]] <- add("E1", "a GBSG hr.threshold = hr.consistency = 3", sprintf("identified %s; rows available %s; reasons: %s",
                  a$row$identified, a$row$rows_available, a$row$unavailable_reasons),
                  ok_run(a) && isFALSE(a$row$identified) && a$row$rows_available == 0 &&
                    grepl("selected no subgroup", a$row$unavailable_reasons), a)
  set.seed(11L); n <- 400L
  d <- data.frame(id = seq_len(n), tr = rep(0:1, length.out = n))
  for (v in paste0("c", 1:5)) d[[v]] <- stats::rbinom(n, 1, 0.4)
  d$time <- stats::rexp(n, 0.1); d$ev <- stats::rbinom(n, 1, 0.7)
  a <- analyze(c_case(d, paste0("c", 1:5), hr.threshold = 1.25, maxk = 2), "E1b", NS, 2026120802L)
  out[[2]] <- add("E1", "b constructed null data, hr.threshold 1.25", sprintf("identified %s; family %s; reasons: %s",
                  a$row$identified, a$row$family, a$row$unavailable_reasons),
                  ok_run(a) && isFALSE(a$row$identified), a)
  a <- analyze(gbsg_case(pconsistency.threshold = 1), "E1c", NS, 2026120803L)
  a2 <- analyze(gbsg_case(hr.consistency = 50), "E1d", 0L, 1L)
  out[[3]] <- add("E1", "c GBSG pconsistency.threshold = 1", sprintf("identified %s; admitted at zero %s; reasons: %s",
                  a$row$identified, a$row$admitted_zero, a$row$unavailable_reasons), ok_run(a), a)
  out[[4]] <- add("E1", "d GBSG hr.consistency = 50 (gate closed; above hr.threshold)", paste(a2$row$error_kind, a2$row$error),
                  identical(a2$row$error_kind, "native_refusal"), a2)
  as.data.frame(data.table::rbindlist(out, fill = TRUE))
}

# E2 -------------------------------------------------------------------------
e2_data <- function(seed) {
  set.seed(seed); n <- 400L
  d <- data.frame(id = seq_len(n), tr = rep(0:1, length.out = n))
  d$h <- blk(n, 1:100)
  for (v in paste0("c", 1:3)) d[[v]] <- stats::rbinom(n, 1, 0.5)
  rate <- 0.1 * ifelse(d$h == 1 & d$tr == 1, 4, 1)
  d$time <- stats::rexp(n, rate); d$ev <- as.integer(d$time < 15); d$time <- pmin(d$time, 15)
  d
}
cases$E2 <- function() {
  for (s in 1:30) {
    d <- e2_data(s)
    cs <- c_case(d, c("h", "c1", "c2", "c3"), maxk = 1)
    st <- stage_only(cs)
    if (st$identified) {
      d0 <- E$mr_exp_exact_rule(matrix(st$fit$beta_sub, ncol = 1L), st$P, detail = TRUE)
      if (sum(d0$admitted) == 1L) break
    }
  }
  a <- analyze(cs, "E2", NS, 2026120804L)
  add("E2", sprintf("constructed, data seed %d (first with exactly one passer)", s),
      sprintf("admitted at zero %s; winner %s (n %s); rows available %s of %s", a$row$admitted_zero, a$row$winner,
              a$row$winner_size, a$row$rows_available, a$row$rows),
      ok_run(a) && isTRUE(a$row$admitted_zero == 1) && isTRUE(a$row$rows_available == 12), a)
}

# E3 / E5a -------------------------------------------------------------------
cases$E3 <- function() {
  base <- analyze(gbsg_case(), "E3_base", 0L, 1L)
  cs <- gbsg_case(confounders.name = c("age", "meno", "size", "grade3", "grade3b", "nodes", "pgr", "er"))
  cs$df$grade3b <- cs$df$grade3
  a <- analyze(cs, "E3", NS, 2026120805L, keep_res = TRUE)
  r <- a$res
  st <- r$calibration$family$status
  pair <- st[grepl("grade3", st$label) & st$K == 2L & lengths(regmatches(st$label, gregexpr("q", st$label))) == 2L, ]
  same_w <- identical(sort(r$members$selected), sort(which(gbsg_data()$er <= 0 & gbsg_data()$size <= 35)))
  # E5a: identical coordinates for the duplicated pairs at every state.
  fit <- r$calibration$fit; lab <- fit$labels
  g3 <- grep("^[^&]*$", lab, value = TRUE)
  o1 <- add("E3", "GBSG + grade3b = grade3", sprintf("winner %s (n %s), same membership as base: %s; base winner %s; dup acted at zero %s, at %s of %s states, changed winner at %s",
                  a$row$winner, a$row$winner_size, same_w, base$row$winner, a$row$k3_zero_dup_acted,
                  a$row$k3_states_dup_acted, a$row$k3_states, a$row$k3_states_dup_changed),
      ok_run(a) && same_w, a)
  # Identical memberships, different labels: count pairs with equal member sets.
  mem <- r$calibration$fit$labels
  P <- environment(r$calibration$selector)$P
  eqpairs <- sum(vapply(seq_along(P$pair_i), function(k) {
    fi <- fit$Psi[, P$pair_i[k]]; fj <- fit$Psi[, P$pair_j[k]]
    isTRUE(all.equal(fi, fj, tolerance = 0)) }, TRUE))
  o2 <- add("E5", "a duplicated column: identical perturbed coefficients", sprintf("%d of %d key-sharing pairs have identical influence columns (exact ties at every state); K3 disagreements %s of %s states",
                  eqpairs, length(P$pair_i), a$row$k3_states_disagree, a$row$k3_states),
      ok_run(a) && eqpairs > 0, a)
  as.data.frame(data.table::rbindlist(list(o1, o2), fill = TRUE))
}

# E4 / E5b -------------------------------------------------------------------
e4_data <- function() {
  set.seed(4L); n <- 400L
  d <- data.frame(id = seq_len(n), tr = rep(0:1, length.out = n))
  d$a <- blk(n, 1:80); d$b <- blk(n, 81:160)
  for (v in paste0("c", 1:2)) d[[v]] <- stats::rbinom(n, 1, 0.5)
  rate <- 0.1 * ifelse(d$a == 1 & d$tr == 1, 4, 1)
  d$time <- stats::rexp(n, rate); d$ev <- as.integer(d$time < 15); d$time <- pmin(d$time, 15)
  d[81:160, c("time", "ev", "tr")] <- d[1:80, c("time", "ev", "tr")]
  d
}
cases$E4 <- function() {
  d <- e4_data()
  cs <- c_case(d, c("a", "b", "c1", "c2"), maxk = 1)
  a <- analyze(cs, "E4", NS, 2026120806L, keep_res = TRUE)
  r <- a$res
  out <- list(add("E4", "replicated outcome blocks a / b", sprintf("winner %s; dup pairs %s; removal acted at zero %s, at %s of %s states; changed the winner at %s states; K3 disagreements %s",
                    a$row$winner, a$row$k3_dup_pairs, a$row$k3_zero_dup_acted, a$row$k3_states_dup_acted, a$row$k3_states,
                    a$row$k3_states_dup_changed, a$row$k3_states_disagree),
                  ok_run(a) && isTRUE(a$row$k3_zero_dup_acted), a))
  if (!is.null(r$calibration$fit)) {
    fit <- r$calibration$fit; P <- environment(r$calibration$selector)$P
    ia <- which(fit$labels == "q1.1"); ib <- which(fit$labels == "q2.1")
    if (length(ia) == 1L && length(ib) == 1L) {
      RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection"); set.seed(2026120807L)
      xi <- matrix(stats::rnorm(nrow(d) * NS), nrow(d))
      states <- fit$beta_sub + crossprod(fit$Psi, xi)[seq_len(P$G), , drop = FALSE]
      states[ib, ] <- states[ia, ]
      w <- r$calibration$selector(states)
      wl <- vapply(seq_len(ncol(states)), function(j) E$mr_exp_exact_literal(P, states[, j]), 1L)
      nb <- sum(w %in% ib, na.rm = TRUE)
      out[[2]] <- add("E5", "b forced exact tie between different memberships (E4 a / b)",
                      sprintf("%d states; selector vs literal disagree at %d; replica b selected at %d; original a at %d",
                              ncol(states), sum(!same_na(w, wl)), nb, sum(w %in% ia)),
                      sum(!same_na(w, wl)) == 0L)
    } else out[[2]] <- add("E5", "b forced exact tie", "replica labels not both in the family", FALSE)
  }
  as.data.frame(data.table::rbindlist(out, fill = TRUE))
}

# E6 -------------------------------------------------------------------------
cases$E6 <- function() {
  d <- gbsg_data()
  n <- nrow(d)
  c0e <- which(d$hormon == 0 & d$status == 1); c1e <- which(d$hormon == 1 & d$status == 1)
  c0n <- which(d$hormon == 0 & d$status == 0); c1n <- which(d$hormon == 1 & d$status == 1 & FALSE)
  nonev <- which(d$status == 0)
  # Block with exactly d0 control events, d1 treated events, size `size`.
  pick <- function(d0, d1, size, off) {
    s <- c(c0e[off + seq_len(d0)], c1e[off + seq_len(d1)])
    c(s, setdiff(nonev, s)[off + seq_len(size - length(s))])
  }
  B <- list(
    n60 = pick(12, 12, 60, 0), n61 = pick(12, 12, 61, 3),
    d0_9 = pick(9, 15, 80, 6), d0_10 = pick(10, 15, 80, 9),
    d1_9 = pick(15, 9, 80, 12), d1_10 = pick(15, 10, 80, 15),
    r1 = pick(20, 20, 120, 20))
  for (nm in names(B)) d[[paste0("b_", nm)]] <- blk(n, B[[nm]])
  r1 <- B$r1
  d$b_r5 <- as.integer(!(seq_len(n) %in% r1[1:5]))   # b_r1 & b_r5 removes 5 of r1
  d$b_r6 <- as.integer(!(seq_len(n) %in% r1[1:6]))   # removes 6
  minp <- 18 / n
  d$b_p17 <- blk(n, pick(9, 8, 17, 30)); d$b_p18 <- blk(n, pick(9, 9, 18, 33))
  covs <- c("age", "meno", "size", "grade3", "nodes", "pgr", "er", grep("^b_", names(d), value = TRUE))
  cs <- gbsg_case(confounders.name = covs, minp = minp)
  cs$df <- d
  a <- analyze(cs, "E6", NS, 2026120808L, keep_res = TRUE)
  if (!is.na(a$row$error_kind)) return(add("E6", "GBSG + boundary columns", paste(a$row$error_kind, a$row$error), FALSE, a))
  st <- a$res$calibration$family$status
  zc <- a$res$analysis$confounders.evaluated
  lab_of <- function(v) { k <- match(v, covs); NA }
  # Map each boundary column to its single-factor "= 1" row by membership size and members.
  find_row <- function(col) {
    mem <- which(d[[col]] == 1)
    cand <- st[st$K == 1L & st$n_mem == length(mem), ]
    cand$label[1L]
  }
  # Identify via zz: rebuild membership from the native df.est is costly; use the
  # recorded zz labels: the boundary columns' factor names contain the column name.
  zz_names <- colnames(a$res$analysis$df.est)
  get_status <- function(col) {
    i <- grep(paste0("^", col, "$|", col), zc)
    q <- paste0("q", match(col, zc), ".1")
    r <- st[st$label == q, ]
    if (!nrow(r)) return(c(label = q, n = NA, status = NA))
    c(label = q, n = r$n_mem, status = r$status_floor_off)
  }
  # b_p18 passes prevalence and then fails event minima (status 3): a block of
  # 18 cannot hold 10 events in each arm.
  exp_status <- c(b_n60 = 4, b_n61 = 7, b_d0_9 = 3, b_d0_10 = 7, b_d1_9 = 3, b_d1_10 = 7, b_p17 = 1, b_p18 = 3)
  got <- t(vapply(names(exp_status), get_status, character(3)))
  q_r1 <- paste0("q", match("b_r1", zc), ".1")
  q_r5 <- paste0("q", match("b_r5", zc), ".1")
  q_r6 <- paste0("q", match("b_r6", zc), ".1")
  s_r5 <- st$status_floor_off[st$label == paste(q_r1, q_r5, sep = " & ")]
  s_r6 <- st$status_floor_off[st$label == paste(q_r1, q_r6, sep = " & ")]
  tabx <- data.frame(column = rownames(got), got, expected_status = exp_status, stringsAsFactors = FALSE)
  tabx <- rbind(tabx, data.frame(column = c("b_r1 & b_r5", "b_r1 & b_r6"), label = c(paste(q_r1, q_r5, sep = " & "), paste(q_r1, q_r6, sep = " & ")),
                                 n = NA, status = c(if (length(s_r5)) s_r5 else NA, if (length(s_r6)) s_r6 else NA),
                                 expected_status = c(2, NA)))
  utils::write.csv(tabx, file.path(OUT, "E6_boundary_status.csv"), row.names = FALSE)
  # "passes" (expected 7) may legitimately be 7 only if the fit succeeds; the
  # pass criterion for those rows is status >= 5 (passed the boundary itself).
  st_num <- suppressWarnings(as.numeric(tabx$status))
  okb <- ifelse(is.na(tabx$expected_status), !is.na(st_num) & st_num != 2,
                ifelse(tabx$expected_status == 7, !is.na(st_num) & st_num >= 5, st_num == tabx$expected_status))
  add("E6", "GBSG + boundary columns (n.min 60/61, d0 9/10, d1 9/10, rmin 5/6, minp = 18/686: prevalence 17/18 of 686)",
      paste(sprintf("%s: %s (exp %s)", tabx$column, tabx$status, ifelse(is.na(tabx$expected_status), "not 2", tabx$expected_status)), collapse = "; "),
      ok_run(a) && all(okb %in% TRUE), a)
}

# E7 -------------------------------------------------------------------------
cases$E7 <- function() {
  base <- analyze(gbsg_case(), "E7_base", 0L, 1L, keep_res = TRUE)
  base_ids <- sort(as.character(gbsg_data()$id[base$res$members$selected]))
  variant <- function(name, mutate, expect_error = NULL, settings = list()) {
    cs <- do.call(gbsg_case, settings)
    cs$df <- mutate(cs$df)
    a <- analyze(cs, paste0("E7_", name), 1000L, 2026120809L, keep_res = TRUE)
    if (!is.null(expect_error)) {
      ok <- !is.na(a$row$error_kind) && grepl(expect_error, a$row$error)
      return(add("E7", name, paste(a$row$error_kind, a$row$error), ok, a))
    }
    sel_ids <- if (!is.null(a$res)) sort(as.character(cs$df[[cs$settings$id.name]][a$res$members$selected])) else NA
    same <- identical(sel_ids, base_ids)
    add("E7", name, sprintf("%s; winner %s (n %s); selected IDs equal base: %s",
                            if (is.na(a$row$error_kind)) "ran" else paste(a$row$error_kind, a$row$error),
                            a$row$winner, a$row$winner_size, same), ok_run(a) && same, a)
  }
  out <- list()
  out[[1]] <- variant("covariate with missing values (nodes, 5 NA)", function(d) { d$nodes[c(3, 50, 200, 400, 600)] <- NA; d })
  out[[2]] <- variant("meno as factor", function(d) { d$meno <- factor(d$meno); d })
  out[[3]] <- variant("grade3 as integer, age integer", function(d) { d$grade3 <- as.integer(d$grade3); d$age <- as.integer(d$age); d })
  out[[4]] <- variant("grade3 as logical", function(d) { d$grade3 <- d$grade3 == 1; d })
  out[[5]] <- variant("treatment as integer", function(d) { d$hormon <- as.integer(d$hormon); d })
  out[[6]] <- variant("treatment as numeric (double)", function(d) { d$hormon <- as.numeric(d$hormon); d })
  out[[7]] <- variant("non-sequential numeric IDs", function(d) { d$id <- d$id * 7L + 1000L; d })
  out[[8]] <- variant("character IDs", function(d) { d$id <- sprintf("S%04d", d$id); d })
  out[[9]] <- variant("rows sorted by time", function(d) d[order(d$time_months), ])
  out[[10]] <- variant("duplicated IDs", function(d) { d$id[2] <- d$id[1]; d }, expect_error = "not unique")
  as.data.frame(data.table::rbindlist(out, fill = TRUE))
}

# E8 -------------------------------------------------------------------------
cases$E8 <- function() {
  cs <- gbsg_case(); n <- nrow(cs$df)
  out <- list()
  b <- make_banks(cs$bank_seed, n, c(observed = 2L, star = 20L, inner = 2L))
  a <- analyze(cs, "E8_min", 0L, 1L, banks = b)
  out[[1]] <- add("E8", "minimum banks observed 2, outer 20, inner 2",
                  sprintf("%s; rows available %s of %s; K5 %s", if (is.na(a$row$error_kind)) "ran" else a$row$error, a$row$rows_available, a$row$rows, a$row$k5_ok),
                  is.na(a$row$error_kind), a)
  b <- make_banks(cs$bank_seed, n, c(observed = 200L, star = 40L, inner = 20L))
  ids <- as.character(cs$df$id)
  for (which_bank in c("observed", "star", "inner")) {
    bb <- b
    rownames(bb[[which_bank]]) <- rev(ids)
    a <- analyze(cs, paste0("E8_rn_", which_bank), 0L, 1L, banks = bb)
    out[[length(out) + 1L]] <- add("E8", paste("row names in the wrong subject order:", which_bank),
                                   paste(a$row$error_kind, a$row$error), !is.na(a$row$error_kind) && grepl("row names differ", a$row$error), a)
  }
  for (which_bank in c("observed", "star", "inner")) {
    bb <- b
    bb[[which_bank]][5, 3] <- NA_real_
    a <- analyze(cs, paste0("E8_nf_", which_bank), 0L, 1L, banks = bb)
    out[[length(out) + 1L]] <- add("E8", paste("non-finite entry (NA):", which_bank),
                                   paste(a$row$error_kind, a$row$error), !is.na(a$row$error_kind) && grepl("finite", a$row$error), a)
    bb <- b
    bb[[which_bank]][7, 2] <- Inf
    a <- analyze(cs, paste0("E8_inf_", which_bank), 0L, 1L, banks = bb)
    out[[length(out) + 1L]] <- add("E8", paste("non-finite entry (Inf):", which_bank),
                                   paste(a$row$error_kind, a$row$error), !is.na(a$row$error_kind) && grepl("finite", a$row$error), a)
  }
  as.data.frame(data.table::rbindlist(out, fill = TRUE))
}

# E9 -------------------------------------------------------------------------
REFUSALS <- list(
  sg_focus = list(args = list(sg_focus = "hr")), sg_focus_maxeff = list(args = list(sg_focus = "maxeff"), name = "sg_focus"),
  consistency_method = list(args = list(consistency_method = "split")),
  outcome_type = list(args = list(outcome_type = "binary")), effect_measure = list(args = list(effect_measure = "OR")),
  use_lasso = list(args = list(use_lasso = TRUE)), use_grf = list(args = list(use_grf = TRUE)),
  use_dina = list(args = list(use_dina = TRUE)), grf_res = list(args = list(grf_res = list(a = 1))),
  grf_cuts = list(args = list(grf_cuts = "er <= 0")), dina_res = list(args = list(dina_res = list(a = 1))),
  dina_cuts = list(args = list(dina_cuts = "er <= 0")), max_subgroups_search = list(args = list(max_subgroups_search = 10)),
  stop_threshold = list(args = list(stop_threshold = 0.9)), stop_threshold_missing = list(drop = "stop_threshold", name = "stop_threshold"),
  adjust_covariates = list(args = list(adjust_covariates = "age")), mr_inference = list(args = list(mr_inference = TRUE)),
  ci_method = list(mr = list(ci_method = "ij")), ij_residual = list(mr = list(ij_residual = "two_term")),
  multiplier = list(mr = list(multiplier = "rademacher")), include_complement = list(mr = list(include_complement = FALSE)),
  seed = list(mr = list(seed = 1.5)))
cases$E9 <- function() {
  df <- gbsg_data()
  base <- route_options(forest_settings(8316951L))
  call_with <- function(spec) {
    args <- utils::modifyList(base, spec$args %||% list(), keep.null = TRUE)
    args[spec$drop %||% character()] <- NULL
    mr <- utils::modifyList(list(multiplier = "gaussian", draws = 20L), spec$mr %||% list())
    tryCatch({
      suppressMessages(suppressWarnings(do.call(mr_exp_forestsearch_ci, c(list(df), args, list(
        mr_inference_args = mr, calibration = list(outer_draws = 20L, inner_draws = 2L), parallel_args = SEQ)))))
      list(kind = "no error", msg = "")
    }, error = function(e) list(kind = err_kind(e), msg = conditionMessage(e)))
  }
  nm <- function(k) REFUSALS[[k]]$name %||% k
  rows <- list()
  keys <- names(REFUSALS)
  for (k in keys) {
    r <- call_with(REFUSALS[[k]])
    rows[[length(rows) + 1L]] <- data.frame(pair = k, kind = r$kind, names_it = grepl(nm(k), r$msg, fixed = TRUE),
                                            msg = substr(r$msg, 1, 160), stringsAsFactors = FALSE)
  }
  prs <- utils::combn(keys, 2L)
  for (j in seq_len(ncol(prs))) {
    k1 <- prs[1, j]; k2 <- prs[2, j]
    if (nm(k1) == nm(k2)) next
    s1 <- REFUSALS[[k1]]; s2 <- REFUSALS[[k2]]
    spec <- list(args = c(s1$args, s2$args), drop = c(s1$drop, s2$drop), mr = c(s1$mr, s2$mr))
    if (length(spec$drop) && any(spec$drop %in% names(spec$args))) next
    r <- call_with(spec)
    rows[[length(rows) + 1L]] <- data.frame(pair = paste(k1, k2, sep = " + "), kind = r$kind,
                                            names_it = grepl(nm(k1), r$msg, fixed = TRUE) || grepl(nm(k2), r$msg, fixed = TRUE),
                                            msg = substr(r$msg, 1, 160), stringsAsFactors = FALSE)
  }
  # m1.threshold with pconsistency.threshold <= 0 (post-search refusal).
  r <- call_with(list(args = list(m1.threshold = 30, pconsistency.threshold = 0)))
  rows[[length(rows) + 1L]] <- data.frame(pair = "m1.threshold = 30 with pconsistency.threshold = 0", kind = r$kind,
                                          names_it = grepl("m1.threshold", r$msg, fixed = TRUE), msg = substr(r$msg, 1, 160))
  tab <- do.call(rbind, rows)
  utils::write.csv(tab, file.path(OUT, "E9_refusals.csv"), row.names = FALSE)
  bad <- tab[!(tab$kind == "refusal" & tab$names_it), ]
  rbind(add("E9", sprintf("%d single settings and %d pairs (+ m1 / pcons 0)", length(keys), nrow(tab) - length(keys) - 1L),
            sprintf("%d of %d refused by name with class mr_exp_forest_refusal; not: %s", nrow(tab) - nrow(bad), nrow(tab),
                    if (nrow(bad)) paste(sprintf("%s [%s: %s]", bad$pair, bad$kind, bad$msg), collapse = " || ") else "none"),
            nrow(bad) == 0L))
}

# E9b: unusual settings that are NOT on the refusal list (probe).
cases$E9b <- function() {
  probe <- list(
    "n.min = NULL (adaptive)" = list(n.min = NULL),
    "is.RCT = FALSE" = list(is.RCT = FALSE),
    "ps_adjust_method = iptw (ps_method glm)" = list(ps_method = "glm", ps_adjust_method = "iptw"),
    "use_twostage = FALSE" = list(use_twostage = FALSE),
    "collapse_cuts = FALSE" = list(collapse_cuts = FALSE),
    "pconsistency.digits = 3" = list(pconsistency.digits = 3),
    "effect.threshold = 1.1 (alias)" = list(effect.threshold = 1.1),
    "minp = 0.1" = list(minp = 0.1),
    "rmin = 0" = list(rmin = 0))
  out <- list()
  for (p in names(probe)) {
    cs <- do.call(gbsg_case, probe[[p]])
    a <- analyze(cs, paste0("E9b_", p), 1000L, 2026120810L)
    out[[length(out) + 1L]] <- add("E9b", p, sprintf("%s; identified %s; winner %s; assertions %s/%s; rows available %s",
                                                     if (is.na(a$row$error_kind)) "ran" else paste(a$row$error_kind, a$row$error),
                                                     a$row$identified, a$row$winner, a$row$assert_A, a$row$assert_B, a$row$rows_available),
                                   (is.na(a$row$error_kind) && is.na(a$row$finding)) || identical(a$row$error_kind, "refusal"), a)
  }
  as.data.frame(data.table::rbindlist(out, fill = TRUE))
}

# E10 ------------------------------------------------------------------------
cases$E10 <- function() {
  out <- list()
  # (a) monotone-likelihood block.
  set.seed(10L); n <- 400L
  d <- data.frame(id = seq_len(n), tr = rep(0:1, length.out = n))
  d$m <- blk(n, 1:100)
  for (v in paste0("c", 1:3)) d[[v]] <- stats::rbinom(n, 1, 0.5)
  d$time <- stats::rexp(n, 0.1); d$ev <- as.integer(d$time < 15); d$time <- pmin(d$time, 15)
  inm <- which(d$m == 1)
  t1 <- inm[d$tr[inm] == 1]; t0 <- inm[d$tr[inm] == 0]
  d$time[t1] <- seq(0.1, 2, length.out = length(t1)); d$ev[t1] <- 1L
  d$time[t0] <- seq(3, 14, length.out = length(t0)); d$ev[t0] <- rep(c(1L, 0L), length.out = length(t0))
  a <- analyze(c_case(d, c("m", "c1", "c2", "c3"), maxk = 1), "E10a", NS, 2026120811L, keep_res = TRUE)
  bm <- if (!is.null(a$res$calibration$fit)) { f <- a$res$calibration$fit; i <- which(f$labels == "q1.1"); if (length(i)) c(f$beta_sub[i], f$se_sub[i]) else NA } else NA
  out[[1]] <- add("E10", "a monotone-likelihood block (all treated events before control events)",
                  sprintf("%s; block coefficient / se %s; identified %s; winner %s",
                          if (is.na(a$row$error_kind)) "ran" else paste(a$row$error_kind, a$row$error),
                          paste(signif(bm, 4), collapse = " / "), a$row$identified, a$row$winner),
                  (is.na(a$row$error_kind) && is.na(a$row$finding)) || identical(a$row$error_kind, "unreplayable"), a)
  # (b) status 5 by the existence rule (d1.min = 0, a block with no treated events).
  set.seed(12L)
  d <- data.frame(id = seq_len(n), tr = rep(0:1, length.out = n))
  d$z <- blk(n, 1:100)
  for (v in paste0("c", 1:3)) d[[v]] <- stats::rbinom(n, 1, 0.5)
  d$time <- stats::rexp(n, 0.1); d$ev <- as.integer(d$time < 15); d$time <- pmin(d$time, 15)
  d$ev[d$z == 1 & d$tr == 1] <- 0L
  a <- analyze(c_case(d, c("z", "c1", "c2", "c3"), maxk = 2, d1.min = 0, d0.min = 5), "E10b", NS, 2026120812L, keep_res = TRUE)
  st5 <- if (!is.null(a$res)) a$res$calibration$family$status else NULL
  n5 <- if (!is.null(st5)) sum(st5$status_floor_off %in% 5L) else NA
  n5n <- if (!is.null(st5)) sum(st5$status_native %in% 5L) else NA
  out[[2]] <- add("E10", "b status 5 (existence: treated arm with no events, d1.min = 0)",
                  sprintf("%s; status-5 combinations: %s floor off, %s native; assertion A %s",
                          if (is.na(a$row$error_kind)) "ran" else paste(a$row$error_kind, a$row$error), n5, n5n, a$row$assert_A),
                  ok_run(a) && isTRUE(n5 > 0), a)
  as.data.frame(data.table::rbindlist(out, fill = TRUE))
}

# E11 ------------------------------------------------------------------------
e11_one <- function(variant, arm) {
  set.seed(13L); n <- 400L
  d <- data.frame(id = seq_len(n), tr = rep(0:1, length.out = n))
  d$h <- blk(n, 1:150)
  for (v in paste0("c", 1:3)) d[[v]] <- stats::rbinom(n, 1, 0.5)
  rate <- 0.1 * ifelse(d$h == 1 & d$tr == 1, 4, 1)
  d$time <- stats::rexp(n, rate); d$ev <- as.integer(d$time < 15); d$time <- pmin(d$time, 15)
  d$ev[d$h == 0 & d$tr == arm] <- 0L
  a <- analyze(c_case(d, c("h", "c1", "c2", "c3"), maxk = 1), paste0("E11", variant), NS, 2026120813L, keep_res = TRUE)
  nf_comp <- if (!is.null(a$res$calibration$fit)) sum(!is.finite(a$res$calibration$fit$se_comp) | !(a$res$calibration$fit$se_comp > 0) |
                                                     !is.finite(a$res$calibration$fit$beta_comp)) else NA
  cf <- if (!is.null(a$res$calibration$fit) && isTRUE(!is.na(a$res$calibration$winner))) {
    f <- a$res$calibration$fit; w <- a$res$calibration$winner
    sprintf("beta_comp %s, se_comp %s", signif(f$beta_comp[w], 4), signif(f$se_comp[w], 4)) } else "no winner"
  sel <- if (!is.null(a$res)) a$res$members$selected else integer()
  comp_ev <- if (length(sel)) sum(d$ev[-sel] == 1 & d$tr[-sel] == arm) else NA
  add("E11", sprintf("%s outside block h: no %s-arm events", variant, if (arm == 0) "control" else "treated"),
      sprintf("%s; winner %s (n %s); winner's complement %s-arm events %s; %s; family complements with non-finite coefficient or scale: %s; rows available %s of %s; reasons: %s",
              if (is.na(a$row$error_kind)) "ran" else paste(a$row$error_kind, a$row$error), a$row$winner, a$row$winner_size,
              if (arm == 0) "control" else "treated", comp_ev, cf, nf_comp, a$row$rows_available, a$row$rows, a$row$unavailable_reasons),
      is.na(a$row$error_kind) && isTRUE(a$row$k4_ok) && isTRUE(a$row$k5_ok) && isTRUE(a$row$k3_states_disagree == 0), a)
}
cases$E11 <- function() as.data.frame(data.table::rbindlist(list(e11_one("a", 0L), e11_one("b", 1L)), fill = TRUE))

# E12 ------------------------------------------------------------------------
cases$E12 <- function() {
  out <- list()
  set.seed(14L); n <- 160L
  d <- data.frame(id = seq_len(n), tr = rep(0:1, length.out = n))
  d$s1 <- blk(n, 1:8); d$s2 <- blk(n, 9:17); d$big <- blk(n, 1:40)
  for (v in paste0("c", 1:2)) d[[v]] <- stats::rbinom(n, 1, 0.5)
  rate <- 0.1 * ifelse(d$big == 1 & d$tr == 1, 3, 1) * ifelse(d$s1 + d$s2 > 0 & d$tr == 1, 4, 1)
  d$time <- stats::rexp(n, rate); d$ev <- 1L
  for (pc in c(0.90, 0.50)) {
    a <- analyze(c_case(d, c("s1", "s2", "big", "c1", "c2"), maxk = 2, n.min = 5, d0.min = 1, d1.min = 1,
                        pconsistency.threshold = pc), paste0("E12_c", pc), NS, 2026120814L)
    out[[length(out) + 1L]] <- add("E12", sprintf("constructed n = 160, n.min 5, d0/d1.min 1, pcons %.2f", pc),
                                   sprintf("%s; N.x<10 can act %s; removed at zero %s; states where it acted %s of %s; winner %s; K3 disagreements %s",
                                           if (is.na(a$row$error_kind)) "ran" else paste(a$row$error_kind, a$row$error),
                                           a$row$n_lt_10_can_act, a$row$nlt10_removed_zero, a$row$k3_states_nlt10_acted,
                                           a$row$k3_states, a$row$winner, a$row$k3_states_disagree),
                                   ok_run(a), a)
  }
  for (pc in c(0.90, 0.50)) {
    a <- analyze(gbsg_case(n.min = 5, d0.min = 2, d1.min = 2, pconsistency.threshold = pc), paste0("E12_gbsg_", pc), NS, 2026120815L)
    out[[length(out) + 1L]] <- add("E12", sprintf("GBSG n.min 5, d0/d1.min 2, pcons %.2f", pc),
                                   sprintf("%s; family %s; N.x<10 can act %s; removed at zero %s; states where it acted %s of %s; winner %s; K3 disagreements %s",
                                           if (is.na(a$row$error_kind)) "ran" else paste(a$row$error_kind, a$row$error),
                                           a$row$family, a$row$n_lt_10_can_act, a$row$nlt10_removed_zero, a$row$k3_states_nlt10_acted,
                                           a$row$k3_states, a$row$winner, a$row$k3_states_disagree),
                                   ok_run(a), a)
  }
  as.data.frame(data.table::rbindlist(out, fill = TRUE))
}

# ---------------------------------------------------------------------------
t0 <- Sys.time()
todo <- setdiff(names(cases), sub("\\.rds$", "", list.files(file.path(OUT, "cases"))))
dir.create(file.path(OUT, "cases"), showWarnings = FALSE)
res <- parallel::mclapply(todo, function(k) {
  if (Sys.time() > DEADLINE) return(NULL)
  r <- tryCatch(cases[[k]](), error = function(e)
    data.frame(case = k, variant = "harness", observed = paste("harness error:", conditionMessage(e)), verdict = "HARNESS"))
  saveRDS(r, file.path(OUT, "cases", paste0(k, ".rds")))
  r
}, mc.cores = 8L, mc.preschedule = FALSE)
all <- data.table::rbindlist(lapply(list.files(file.path(OUT, "cases"), full.names = TRUE), readRDS), fill = TRUE)
utils::write.csv(all, file.path(OUT, "E_results.csv"), row.names = FALSE)
writeLines(sprintf("Block E wall-clock %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))), file.path(OUT, "E_timing.txt"))
print(as.data.frame(all[, .(case, variant, verdict, observed)]))
