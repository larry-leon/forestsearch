# Exact native replay on the forest-search route of mr_exp_forestsearch_ci()
# (dev/tasks/TASK_fs_exact_forest_replay_v03.md, Phase 3).
#
# The literal pipeline, engine$mr_exp_exact_literal(), applies the native
# functions themselves at one coefficient state: the strict effect screen,
# remove_near_duplicate_subgroups(), the rounded consistency rule and
# sort_subgroups(sg_focus = "maxeffCons"). Expected outcomes come from it, not
# from hand-written values, wherever the task asks for the native answer.

exact_engine <- function() environment(mr_exp_forestsearch_ci)

exact_settings <- function(...) {
  modifyList(list(hr.threshold = 1, hr.threshold.consistency = 1, hr.consistency = 1,
                  gate_threshold = 1, pconsistency.threshold = 0.90, pconsistency.digits = 2L),
             list(...))
}

# A family table in the search's layout; L and U from the hazard ratio and se.
exact_table <- function(hr, se, K = 1, n = 100 + seq_along(hr), E = 50, d1 = 25,
                        m1 = NA_real_, m0 = NA_real_, L = NULL, U = NULL) {
  G <- length(hr)
  z <- stats::qnorm(0.975)
  data.frame(kk = seq_len(G), K = rep_len(K, G), n = rep_len(n, G), E = rep_len(E, G),
             d1 = rep_len(d1, G), m1 = rep_len(m1, G), m0 = rep_len(m0, G), HR = hr,
             L = if (is.null(L)) hr * exp(-z * se) else L,
             U = if (is.null(U)) hr * exp(z * se) else U)
}

exact_literal_states <- function(engine, P, beta) {
  vapply(seq_len(ncol(beta)), function(s) engine$mr_exp_exact_literal(P, beta[, s]), 1L)
}

gbsg_table4 <- function() {
  df <- survival::gbsg
  transform(df, id = seq_len(nrow(df)), time_months = rfstime / 30.4375,
            grade3 = ifelse(grade == "3", 1, 0))
}

gbsg_forest_args <- function(seed = 8316951L) {
  list(outcome.name = "time_months", event.name = "status", treat.name = "hormon",
       id.name = "id", is.RCT = TRUE, est.scale = "hr",
       confounders.name = c("age", "meno", "size", "grade3", "nodes", "pgr", "er"),
       conf.cont_jcuts = list(er = 10, pgr = 10), conf_force = c("er <= 0", "pgr <= 0"),
       n.min = 60, d0.min = 10, d1.min = 10, maxk = 2, hr.threshold = 1,
       stop_threshold = NULL, seedit = seed, quiet = TRUE,
       subgroup_method = "consistency", sg_focus = "maxeffCons",
       consistency_method = "resample", hr.consistency = 1,
       pconsistency.threshold = 0.90, pconsistency.digits = 2)
}

gbsg_banks <- function(n, observed, star, inner, seed = 8316951L) {
  old_kind <- RNGkind()
  on.exit(RNGkind(old_kind[1L], old_kind[2L], old_kind[3L]), add = TRUE)
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(seed)
  list(observed = matrix(stats::rnorm(n * observed), n), star = matrix(stats::rnorm(n * star), n),
       inner = matrix(stats::rnorm(n * inner), n))
}

run_gbsg_forest <- function(banks, ...) {
  df <- gbsg_table4()
  seed <- 8316951L
  args <- modifyList(gbsg_forest_args(seed), list(...))
  suppressMessages(do.call(mr_exp_forestsearch_ci, c(list(df), args, list(
    mr_inference_args = list(multiplier = "gaussian", draws = ncol(banks$observed), seed = seed,
                             include_complement = TRUE),
    calibration = list(observed_bank = banks$observed, star = banks$star, inner = banks$inner,
                       seed = seed),
    parallel_args = list(plan = "sequential", workers = 1L, show_message = FALSE)))))
}

# ---------------------------------------------------------------------------
# 1. Selector
# ---------------------------------------------------------------------------
test_that("selector: strict effect screen at hr.threshold, inclusive consistency-stage floor", {
  skip_on_cran()
  engine <- exact_engine()
  hr <- c(2, 1.6)
  tab <- exact_table(hr, se = c(0.1, 0.1))
  zero <- matrix(log(hr), ncol = 1L)
  # At zero perturbation the hazard ratio is the observed value exactly, so a
  # candidate at hr.threshold is not admitted by the strict search screen ...
  P <- engine$mr_exp_exact_params(tab, log(hr), c(0.1, 0.1), exact_settings(hr.threshold = 2))
  expect_identical(engine$mr_exp_exact_rule(zero, P), NA_integer_)
  expect_identical(engine$mr_exp_exact_literal(P, log(hr)), NA_integer_)
  P <- engine$mr_exp_exact_params(tab, log(hr), c(0.1, 0.1), exact_settings(hr.threshold = 1.6))
  expect_identical(engine$mr_exp_exact_rule(zero, P), 1L)
  d <- engine$mr_exp_exact_rule(zero, P, detail = TRUE)
  expect_identical(as.vector(d$screen), c(TRUE, FALSE))
  expect_identical(engine$mr_exp_exact_literal(P, log(hr)), 1L)
  # ... while the consistency stage's own re-filter (HR >= hr.threshold) is
  # inclusive.
  P <- engine$mr_exp_exact_params(tab, log(hr), c(0.1, 0.1),
                                  exact_settings(hr.threshold = 1, hr.threshold.consistency = 2))
  expect_identical(engine$mr_exp_exact_rule(zero, P), 1L)
  expect_identical(engine$mr_exp_exact_literal(P, log(hr)), 1L)
  P <- engine$mr_exp_exact_params(tab, log(hr), c(0.1, 0.1),
                                  exact_settings(hr.threshold = 1, hr.threshold.consistency = 2.0000001))
  expect_identical(engine$mr_exp_exact_rule(zero, P), NA_integer_)
  expect_identical(engine$mr_exp_exact_literal(P, log(hr)), NA_integer_)
  # The has_subgroups gate (HR > hr.consistency over the screen survivors):
  # with the consistency rule admitting everything (pconsistency.threshold =
  # 0), a hazard ratio equal to hr.consistency leaves nothing selected, and
  # one just below it lets candidate 1 through.
  P <- engine$mr_exp_exact_params(tab, log(hr), c(0.1, 0.1),
                                  exact_settings(hr.consistency = 2, gate_threshold = 2,
                                                 pconsistency.threshold = 0))
  expect_identical(engine$mr_exp_exact_rule(zero, P), NA_integer_)
  expect_identical(engine$mr_exp_exact_literal(P, log(hr)), NA_integer_)
  P <- engine$mr_exp_exact_params(tab, log(hr), c(0.1, 0.1),
                                  exact_settings(hr.consistency = 1.99, gate_threshold = 1.99,
                                                 pconsistency.threshold = 0))
  expect_identical(engine$mr_exp_exact_rule(zero, P), 1L)
  expect_identical(engine$mr_exp_exact_literal(P, log(hr)), 1L)
})

test_that("selector: the rounded consistency floor is inclusive at pconsistency.threshold", {
  skip_on_cran()
  engine <- exact_engine()
  se <- c(0.4, 0.25)
  hr <- c(3, 2.5)
  tab <- exact_table(hr, se)
  P <- engine$mr_exp_exact_params(tab, log(hr), se, exact_settings())
  # Candidate 1 at a rounded Pcons of exactly 0.90 is admitted and wins;
  # just below 0.895 it rounds to 0.89 and candidate 2 wins.
  b_at <- stats::qnorm(0.95) * se[1L]
  b_below <- stats::qnorm(0.9465) * se[1L]
  expect_identical(round(2 * stats::pnorm(b_at / se[1L]) - 1, 2), 0.9)
  expect_identical(round(2 * stats::pnorm(b_below / se[1L]) - 1, 2), 0.89)
  # Candidate 1 must still have the larger hazard ratio at those states.
  beta <- cbind(c(b_at, 0.5), c(b_below, 0.5))
  expect_true(all(hr[1L] * exp(beta[1L, ] - log(hr[1L])) > hr[2L] * exp(beta[2L, ] - log(hr[2L]))))
  expect_identical(exact_literal_states(engine, P, beta), c(1L, 2L))
  expect_identical(engine$mr_exp_exact_selector(P)(beta), c(1L, 2L))
  # pconsistency.threshold <= 0 admits every pool member; > 1 admits none.
  P0 <- engine$mr_exp_exact_params(tab, log(hr), se, exact_settings(pconsistency.threshold = 0))
  P1 <- engine$mr_exp_exact_params(tab, log(hr), se, exact_settings(pconsistency.threshold = 1.01))
  low <- cbind(c(0.02, 0.01))
  expect_identical(engine$mr_exp_exact_rule(low, P0), engine$mr_exp_exact_literal(P0, low[, 1L]))
  expect_identical(engine$mr_exp_exact_rule(low, P0), 1L)
  expect_identical(engine$mr_exp_exact_rule(low, P1), NA_integer_)
  expect_identical(engine$mr_exp_exact_literal(P1, low[, 1L]), NA_integer_)
})

test_that("selector: ties are resolved as sort_subgroups() resolves them", {
  skip_on_cran()
  engine <- exact_engine()
  se <- rep(0.1, 2L)
  zero_pick <- function(hr, K, n = c(101, 102)) {
    tab <- exact_table(hr, se, K = K, n = n)
    P <- engine$mr_exp_exact_params(tab, log(hr), se, exact_settings())
    c(selector = engine$mr_exp_exact_rule(matrix(log(hr), ncol = 1L), P),
      literal = engine$mr_exp_exact_literal(P, log(hr)))
  }
  # Equal hazard ratios: the smaller K wins, whatever the enumeration order.
  expect_identical(unname(zero_pick(c(1.8, 1.8), K = c(2, 1))), c(2L, 2L))
  expect_identical(unname(zero_pick(c(1.8, 1.8), K = c(1, 2))), c(1L, 1L))
  # Equal hazard ratios and K, different counts: the first in enumeration order.
  expect_identical(unname(zero_pick(c(1.8, 1.8), K = c(2, 2))), c(1L, 1L))
  # Hazard ratios that differ only beyond 15 significant digits are equal in
  # the consistency stage's character row, so K decides ...
  h_up <- 1.5 + 2 * .Machine$double.eps
  expect_true(h_up > 1.5)
  expect_identical(as.character(h_up), "1.5")
  expect_identical(unname(zero_pick(c(h_up, 1.5), K = c(2, 1))), c(2L, 2L))
  # ... and with K equal, the preview order (-HR) puts the larger first.
  expect_identical(unname(zero_pick(c(1.5, h_up), K = c(1, 1))), c(2L, 2L))
  expect_identical(unname(zero_pick(c(h_up, 1.5), K = c(1, 1))), c(1L, 1L))
  # Hazard ratios that differ within 15 significant digits are ordered by HR.
  expect_identical(unname(zero_pick(c(1.5, 1.5 + 1e-12), K = c(1, 2))), c(2L, 2L))
})

test_that("selector: nothing admitted gives NA; a non-finite coefficient is never admitted", {
  skip_on_cran()
  engine <- exact_engine()
  hr <- c(2, 1.6, 1.3)
  se <- c(0.1, 0.1, 0.1)
  P <- engine$mr_exp_exact_params(exact_table(hr, se), log(hr), se, exact_settings())
  beta <- cbind(log(c(0.9, 0.8, 0.7)),             # nothing above hr.threshold
                c(Inf, log(1.6), log(1.3)),        # an infinite coefficient
                c(NaN, NA, log(1.3)),
                c(-Inf, NA, NaN),
                c(NA, Inf, log(1.3)),
                rep(NA_real_, 3L))
  expected <- c(NA_integer_, 2L, 3L, NA_integer_, 3L, NA_integer_)
  expect_identical(engine$mr_exp_exact_selector(P)(beta), expected)
  expect_identical(exact_literal_states(engine, P, beta), expected)
  d <- engine$mr_exp_exact_rule(beta, P, detail = TRUE)
  expect_false(any(d$admitted[!is.finite(beta)]))
  expect_false(anyNA(d$admitted))
})

test_that("selector agrees with the literal pipeline on random states", {
  skip_on_cran()
  engine <- exact_engine()
  set.seed(20261207L)
  G <- 40L
  K <- sample(1:2, G, replace = TRUE)
  hr <- exp(stats::runif(G, -0.3, 0.9))
  se <- stats::runif(G, 0.12, 0.45)
  n <- sample(60:120, G, replace = TRUE)
  E <- pmin(n, sample(30:60, G, replace = TRUE))
  d1 <- pmin(E, sample(12:30, G, replace = TRUE))
  # Several exact duplicates (same membership: every column equal) so that
  # near-duplicate removal takes part.
  dup <- c(5L, 9L, 17L, 23L, 31L)
  src <- c(4L, 8L, 16L, 22L, 30L)
  K[dup] <- K[src]; hr[dup] <- hr[src]; se[dup] <- se[src]; n[dup] <- n[src]
  E[dup] <- E[src]; d1[dup] <- d1[src]
  tab <- exact_table(hr, se, K = K, n = n, E = E, d1 = d1)
  for (pthr in c(0.90, 0.80)) {
    P <- engine$mr_exp_exact_params(tab, log(hr), se, exact_settings(pconsistency.threshold = pthr))
    S <- 300L
    beta <- log(hr) + matrix(stats::rnorm(G * S), G) * se * 1.5
    beta[sample(length(beta), 60L)] <- NA
    beta[sample(length(beta), 10L)] <- Inf
    sel <- engine$mr_exp_exact_selector(P)(beta)
    lit <- exact_literal_states(engine, P, beta)
    expect_identical(sel, lit)
    expect_true(sum(!is.na(sel)) > 100L)
    expect_true(length(unique(sel[!is.na(sel)])) > 5L)
  }
})

# ---------------------------------------------------------------------------
# 2. Near-duplicate removal
# ---------------------------------------------------------------------------
test_that("near-duplicate removal acts as remove_near_duplicate_subgroups() does", {
  skip_on_cran()
  engine <- exact_engine()
  ns <- asNamespace("forestsearch")
  # Candidates 1 and 2 share K, n, E, d1, m1 and m0; their hazard ratios and
  # limits round to the same values at 0.001 at the observed state.
  # Candidate 3 has other counts.
  hr <- c(2, 2, 1.5)
  se <- c(0.35, 0.25, 0.1)
  L <- c(1.2, 1.2, 1.5 * exp(-1.96 * 0.1))
  U <- c(3.3, 3.3, 1.5 * exp(1.96 * 0.1))
  tab <- exact_table(hr, se, K = 2, n = c(80, 80, 120), E = c(40, 40, 60), d1 = c(20, 20, 30),
                     L = L, U = U)
  P <- engine$mr_exp_exact_params(tab, log(hr), se, exact_settings())
  expect_identical(cbind(P$pair_i, P$pair_j), cbind(1L, 2L))
  # The native step on the perturbed table at one state: the candidates it keeps.
  native_kept <- function(b) {
    d <- b - log(hr)
    t <- data.table::data.table(grp = as.numeric(seq_along(hr)), K = P$K, n = P$n, E = P$E,
                                d1 = P$d1, m1 = P$m1, m0 = P$m0, HR = hr * exp(d),
                                `L(HR)` = L * exp(d), `U(HR)` = U * exp(d))
    t <- data.table::setorder(t, -HR, K)
    sort(as.integer(ns$remove_near_duplicate_subgroups(t)$grp))
  }
  check_state <- function(b) {
    d <- engine$mr_exp_exact_rule(matrix(b, ncol = 1L), P, detail = TRUE)
    expect_true(all(d$pool[, 1L]))
    expect_identical(which(!d$removed[, 1L]), native_kept(b))
    lit <- engine$mr_exp_exact_literal(P, b)
    expect_identical(d$winner, lit)
    list(removed = which(d$removed[, 1L]), winner = lit)
  }
  # (a) Identical rows: the first in enumeration order is kept.
  a <- check_state(log(hr))
  expect_identical(a$removed, 2L)
  # (b) Candidate 2 slightly larger, all three columns still round equal:
  #     the native order (-HR) puts it first, so candidate 1 is removed.
  b <- check_state(log(hr) + c(0, 1e-5, 0))
  expect_identical(b$removed, 1L)
  # (c) Hazard ratios that round apart are both kept.
  cc <- check_state(log(hr) + c(0, 0.01, 0))
  expect_length(cc$removed, 0L)
  # (d) The removal changes the winner. At a state where both duplicates sit
  #     between their consistency cut-offs, the kept candidate 1 (larger se)
  #     fails consistency and candidate 2 (smaller se), which would pass, is
  #     removed: the winner falls to candidate 3.
  p_eff <- ns$.fs_pcons_eff(0.90, 2)
  cut <- stats::qnorm((1 + p_eff) / 2) * se[1:2]
  x <- mean(cut)
  dd <- check_state(c(x, x, log(1.5)))
  expect_identical(dd$removed, 2L)
  expect_identical(dd$winner, 3L)
  # Without candidate 1 in the family, candidate 2 wins at the same state.
  P2 <- engine$mr_exp_exact_params(tab[2:3, ], log(hr[2:3]), se[2:3], exact_settings())
  expect_identical(engine$mr_exp_exact_literal(P2, c(x, log(1.5))), 1L)
  expect_identical(engine$mr_exp_exact_rule(matrix(c(x, log(1.5)), ncol = 1L), P2), 1L)
  # (e) With candidate 2 slightly larger at that state, candidate 2 is kept
  #     and wins.
  e <- check_state(c(x, x + 1e-6, log(1.5)))
  expect_identical(e$removed, 1L)
  expect_identical(e$winner, 2L)
  # (f) A duplicate outside the pool does not remove the other.
  P3 <- engine$mr_exp_exact_params(tab, log(hr), se, exact_settings(hr.threshold.consistency = 1.9))
  b3 <- log(hr) + c(log(0.94), log(0.96), 0)   # HR 1.88 (out of pool) and 1.92
  d3 <- engine$mr_exp_exact_rule(matrix(b3, ncol = 1L), P3, detail = TRUE)
  expect_false(any(d3$removed))
  expect_identical(d3$winner, engine$mr_exp_exact_literal(P3, b3))
})

test_that("near-duplicate removal matches the literal pipeline on random states of a duplicate-rich family", {
  skip_on_cran()
  engine <- exact_engine()
  set.seed(7L)
  # Pairs and a triple with equal fixed columns; within each group the
  # observed hazard ratios differ by less than the rounding tolerance or not
  # at all, so small perturbations move them across the rounding boundary.
  base_hr <- c(1.9, 1.9, 1.9004, 1.6, 1.6, 1.45, 1.45002, 1.3)
  G <- length(base_hr)
  se <- c(0.2, 0.2, 0.21, 0.15, 0.3, 0.12, 0.12, 0.1)
  grp <- c(1, 1, 1, 2, 2, 3, 3, 4)
  tab <- exact_table(base_hr, se, K = 2, n = 70 + 10 * grp, E = 30 + 5 * grp, d1 = 15 + grp,
                     L = c(1.3, 1.3, 1.3, 1.1, 1.1, 1.15, 1.15, 1.07),
                     U = c(2.8, 2.8, 2.8, 2.3, 2.3, 1.83, 1.83, 1.58))
  P <- engine$mr_exp_exact_params(tab, log(base_hr), se, exact_settings())
  expect_identical(nrow(cbind(P$pair_i, P$pair_j)), 5L)
  S <- 400L
  shift <- matrix(stats::rnorm(S), G, S, byrow = TRUE) * 0.2
  beta <- log(base_hr) + shift + matrix(stats::rnorm(G * S), G) * 4e-5
  d <- engine$mr_exp_exact_rule(beta, P, detail = TRUE)
  lit <- exact_literal_states(engine, P, beta)
  expect_identical(d$winner, lit)
  acted <- colSums(d$removed) > 0L
  expect_true(sum(acted) > 50L)
})

# ---------------------------------------------------------------------------
# 3. Family boundaries on small constructed survival data
# ---------------------------------------------------------------------------
test_that("family boundaries: n.min, d0.min, rmin and minp act as the native search does", {
  skip_on_cran()
  set.seed(1L)
  n <- 400L
  d <- data.frame(id = seq_len(n), tr = rep(0:1, length.out = n))
  blk <- function(i) as.integer(seq_len(n) %in% i)
  # Each covariate's "= 1" subgroup is a block of subjects.
  d$e  <- blk(1:70)      # 10 control-arm events (d0.min): kept
  d$f  <- blk(71:140)    #  9 control-arm events: omitted
  d$s  <- blk(141:200)   # size 60 = n.min: omitted
  d$t  <- blk(141:201)   # size 61 = n.min + 1: kept
  d$r1 <- blk(201:300)
  d$r2 <- blk(206:400)   # r1 & r2 removes exactly rmin = 5 of r1: omitted
  d$r3 <- blk(207:400)   # r1 & r3 removes 6: kept
  d$p  <- blk(391:399)   # prevalence 9 / 400 = 0.0225 < minp = 0.025: omitted
  d$ev <- 1L
  ctrl_e <- which(d$e == 1L & d$tr == 0L); d$ev[ctrl_e[-(1:10)]] <- 0L
  ctrl_f <- which(d$f == 1L & d$tr == 0L); d$ev[ctrl_f[-(1:9)]] <- 0L
  d$time <- stats::rexp(n, 0.1)
  covs <- c("e", "f", "s", "t", "r1", "r2", "r3", "p")
  # A very high effect threshold: the native search selects nothing, so the
  # route stops after the family, its fit and the assertions.
  res <- suppressMessages(mr_exp_forestsearch_ci(
    d, outcome.name = "time", event.name = "ev", treat.name = "tr", id.name = "id",
    confounders.name = covs, n.min = 60, d0.min = 10, d1.min = 10, maxk = 2,
    hr.threshold = 1e4, hr.consistency = 1, stop_threshold = NULL, quiet = TRUE,
    subgroup_method = "consistency", sg_focus = "maxeffCons", use_grf = FALSE, use_lasso = FALSE,
    mr_inference_args = list(draws = 10L), calibration = list(outer_draws = 20L, inner_draws = 2L),
    parallel_args = list(plan = "sequential")))
  fam <- res$calibration$family
  expect_identical(fam$assertions$A, "passed")
  expect_identical(fam$assertions$B, "passed")
  expect_true(is.na(res$calibration$winner))
  expect_false(any(res$intervals$available))
  st <- fam$status
  q <- function(v) paste0("q", match(v, covs), ".1")
  row <- function(label) st[st$label == label, , drop = FALSE]
  # Labels map to the covariates' "= 1" subgroups.
  expect_identical(vapply(covs, function(v) row(q(v))$n_mem, 1L),
                   stats::setNames(as.integer(colSums(d[covs])), covs))
  in_family <- function(label) identical(row(label)$status_floor_off, 7L)
  expect_true(in_family(q("e")))
  expect_identical(row(q("f"))$status_floor_off, 3L)
  expect_identical(row(q("s"))$status_floor_off, 4L)
  expect_true(in_family(q("t")))
  r12 <- row(paste(q("r1"), q("r2"), sep = " & "))
  r13 <- row(paste(q("r1"), q("r3"), sep = " & "))
  expect_identical(c(r12$n_mem, r13$n_mem), c(95L, 94L))
  expect_identical(r12$status_floor_off, 2L)
  expect_true(in_family(r13$label))
  expect_identical(row(q("p"))$status_floor_off, 1L)
  # Every family member is a status-7 combination; its size is the count.
  expect_identical(fam$family_size, sum(st$status_floor_off %in% 7L))
  expect_identical(length(res$calibration$fit$beta_sub), fam$family_size)
})

# ---------------------------------------------------------------------------
# 4. GBSG with the Table 4 forest settings
# ---------------------------------------------------------------------------
test_that("GBSG, Table 4 forest settings: family, winner, assertions, six procedures", {
  skip_on_cran()
  df <- gbsg_table4()
  banks <- gbsg_banks(nrow(df), observed = 200L, star = 40L, inner = 20L)
  res <- run_gbsg_forest(banks)
  fam <- res$calibration$family
  expect_s3_class(res, "mr_exp_calibration")
  expect_identical(fam$family_size, 1410L)
  expect_identical(fam$size_only_family_size, 1744L)
  expect_identical(fam$diagnosis$all_enumerated, c(142L, 0L, 126L, 489L, 44L, 0L, 1289L, 121L, 0L))
  expect_identical(fam$diagnosis$size_only_family, c(0L, 0L, 124L, 206L, 4L, 0L, 1289L, 121L, 0L))
  expect_identical(fam$assertions$A, "passed")
  expect_identical(fam$assertions$B, "passed")
  expect_identical(paste(res$analysis$sg.harm, collapse = " & "), "{er <= 0} & {size <= 35}")
  expect_length(res$members$selected, 61L)
  expect_false(fam$n_lt_10_can_act)
  rows <- res$intervals
  expect_identical(nrow(rows), 8L)
  expect_identical(unique(rows$source), "exact replay family")
  expect_true(all(rows$available))
  sim <- fs_ff_simultaneous(res, banks$star)$intervals
  expect_true(all(is.finite(sim$lower_95_two_sided) & is.finite(sim$upper_95_two_sided)))
  expect_setequal(unique(sim$target), c("selected", "complement"))
  # The selector equals the literal pipeline at zero perturbation and on
  # Gaussian states beta + crossprod(Psi, xi).
  engine <- exact_engine()
  fit <- res$calibration$fit
  P <- environment(res$calibration$selector)$P
  G <- P$G
  expect_identical(res$calibration$selector(matrix(fit$beta_sub, ncol = 1L)), res$calibration$winner)
  expect_identical(engine$mr_exp_exact_literal(P, fit$beta_sub), res$calibration$winner)
  set.seed(42L)
  xi <- matrix(stats::rnorm(nrow(df) * 60L), nrow(df))
  states <- fit$beta_sub + crossprod(fit$Psi[, seq_len(G)], xi)
  expect_identical(res$calibration$selector(states), exact_literal_states(engine, P, states))
})

# ---------------------------------------------------------------------------
# 5. m1.threshold
# ---------------------------------------------------------------------------
test_that("a finite m1.threshold on GBSG: assertions pass and the family shrinks as the native filter implies", {
  skip_on_cran()
  df <- gbsg_table4()
  banks <- gbsg_banks(nrow(df), observed = 200L, star = 40L, inner = 20L)
  m1_thr <- 30
  res <- run_gbsg_forest(banks, m1.threshold = m1_thr)
  fam <- res$calibration$family
  expect_identical(fam$assertions$A, "passed")
  expect_identical(fam$assertions$B, "passed")
  expect_true(fam$m1_threshold_acts)
  expect_identical(fam$settings$m1.threshold, m1_thr)
  st <- fam$status
  expect_identical(sum(st$status_floor_off %in% 7L), 1410L)
  expect_true(length(fam$m1_removed) > 0L)
  expect_identical(fam$family_size, 1410L - length(fam$m1_removed))
  # On the native effect-screen survivors, membership in m1_removed is the
  # native filter: m1 missing or above the threshold.
  hs <- as.data.frame(res$analysis$find.grps$out.found$hr.subgroups, check.names = FALSE)
  native_drop <- is.na(hs$m1) | hs$m1 > m1_thr
  expect_true(any(native_drop) && any(!native_drop))
  expect_identical(hs$grp %in% fam$m1_removed, native_drop)
  expect_identical(length(res$calibration$fit$beta_sub), fam$family_size)
  # The winner, when there is one, satisfies the filter.
  if (!is.na(res$calibration$winner)) {
    w <- environment(res$calibration$selector)$P$m1[res$calibration$winner]
    expect_true(!is.na(w) && w <= m1_thr)
  }
})

# ---------------------------------------------------------------------------
# 6. Refusals
# ---------------------------------------------------------------------------
test_that("each unsupported setting is refused by name", {
  skip_on_cran()
  df <- gbsg_table4()
  base <- gbsg_forest_args()
  call_with <- function(..., mr_inference_args = list(multiplier = "gaussian", draws = 20L),
                        drop = character()) {
    args <- modifyList(base, list(...))
    args[drop] <- NULL
    suppressMessages(do.call(mr_exp_forestsearch_ci, c(list(df), args, list(
      mr_inference_args = mr_inference_args,
      calibration = list(outer_draws = 20L, inner_draws = 2L),
      parallel_args = list(plan = "sequential")))))
  }
  refused <- function(expr, pattern) {
    expect_error(expr, pattern, class = "mr_exp_forest_refusal")
  }
  refused(call_with(sg_focus = "hr"), "sg_focus")
  refused(call_with(sg_focus = "maxeff"), "sg_focus")
  refused(call_with(consistency_method = "split"), "consistency_method")
  # Binary outcomes are supported (test-mr-exp-binary-exact.R); other GLM
  # outcome types are still refused.
  refused(call_with(outcome_type = "continuous"), "outcome_type")
  refused(call_with(effect_measure = "OR"), "effect_measure")
  refused(call_with(use_lasso = TRUE), "use_lasso")
  refused(call_with(use_grf = TRUE), "use_grf")
  refused(call_with(use_dina = TRUE), "use_dina")
  refused(call_with(grf_res = list(a = 1)), "grf_res")
  refused(call_with(grf_cuts = "er <= 0"), "grf_cuts")
  refused(call_with(dina_res = list(a = 1)), "dina_res")
  refused(call_with(dina_cuts = "er <= 0"), "dina_cuts")
  refused(call_with(max_subgroups_search = 10), "max_subgroups_search")
  refused(call_with(drop = "stop_threshold"), "stop_threshold = NULL")
  refused(call_with(stop_threshold = 0.9), "stop_threshold = NULL")
  refused(call_with(adjust_covariates = "age"), "adjust_covariates")
  refused(call_with(mr_inference = TRUE), "mr_inference")
  refused(call_with(mr_inference_args = list(ci_method = "ij")), "ci_method")
  refused(call_with(mr_inference_args = list(ij_residual = "two_term")), "ij_residual")
  refused(call_with(mr_inference_args = list(multiplier = "rademacher")), "multiplier")
  refused(call_with(mr_inference_args = list(include_complement = FALSE)), "include_complement")
  refused(call_with(mr_inference_args = list(seed = 1.5)), "seed")
  # A saved forestsearch fit is refused: the route needs new data.
  saved <- structure(list(subgroup_method = "consistency"), class = "forestsearch")
  expect_error(mr_exp_forestsearch_ci(saved), "requires new data")
})

# ---------------------------------------------------------------------------
# 7. DINA and GRF, pinned to the d7273caf reference build
# ---------------------------------------------------------------------------
# Values printed by the reference build (~/R/fs-mr-dev/d7273caf1919) with the
# Table 4 settings of
# development_experimental/learner_ci_2026-12-03/three_method_installed_ci/examples.R,
# banks observed 200, outer 20, inner 20, sequential.
learner_call <- function(identifier) {
  df <- gbsg_table4()
  seed <- 8316951L
  common <- list(
    df.analysis = df, outcome.name = "time_months", event.name = "status",
    treat.name = "hormon", id.name = "id", is.RCT = TRUE, est.scale = "hr",
    confounders.name = c("age", "meno", "size", "grade3", "nodes", "pgr", "er"),
    conf.cont_jcuts = list(er = 10, pgr = 10), conf_force = c("er <= 0", "pgr <= 0"),
    n.min = 60, d0.min = 10, d1.min = 10, maxk = 2, hr.threshold = 1,
    stop_threshold = NULL, seedit = seed, quiet = TRUE, mr_inference = TRUE,
    mr_inference_args = list(ci_method = "ij", ij_residual = "two_term",
                             multiplier = "gaussian", draws = 200L,
                             seed = seed, include_complement = TRUE),
    calibration = list(outer_draws = 20L, inner_draws = 20L, seed = seed),
    parallel_args = list(plan = "sequential", workers = 1L, show_message = FALSE))
  ids <- list(
    DINA = list(subgroup_method = "dina", sg_focus = "eff", dina_select_statistic = "effect"),
    GRF = list(subgroup_method = "grf", sg_focus = "eff", grf_selection = "frontier",
               grf_select_statistic = "effect", grf_depth = 2L, dmin.grf = 0))
  old_kind <- RNGkind()
  on.exit(RNGkind(old_kind[1L], old_kind[2L], old_kind[3L]), add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  suppressMessages(do.call(mr_exp_forestsearch_ci, c(common, ids[[identifier]])))
}

learner_layout <- list(
  target = c("selected", "selected", "complement", "complement", "selected", "selected",
             "complement", "complement"),
  method = c("Naive unadjusted", "Original normal MR-IJ", "Naive unadjusted",
             "Original normal MR-IJ", "calibrated_ij", "calibrated_ordinary", "calibrated_ij",
             "calibrated_ordinary"))

expect_pinned_learner <- function(res, rule, size, estimate, lower, upper) {
  expect_identical(paste(res$analysis$sg.harm, collapse = " & "), rule)
  expect_length(res$members$selected, size)
  iv <- res$intervals
  expect_identical(iv$target, learner_layout$target)
  expect_identical(iv$method, learner_layout$method)
  expect_true(all(iv$available))
  expect_equal(iv$estimate, estimate, tolerance = 1e-8)
  expect_equal(iv$lower_95_two_sided, lower, tolerance = 1e-8)
  expect_equal(iv$upper_95_two_sided, upper, tolerance = 1e-8)
}

test_that("DINA route reproduces the reference build", {
  skip_on_cran()
  expect_pinned_learner(learner_call("DINA"), "{grade3 >= 1} & {pgr <= 10}", 89L,
    estimate = c(0.46960251283490073, 0.18904541541243153, -0.46351002622854315,
                 -0.46889704577321573, 0.18904541541243153, 0.18904541541243153,
                 -0.46889704577321573, -0.46889704577321573),
    lower = c(-0.1282803668187586, -1.0748108875575764, -0.7292300575060261,
              -0.84610589848767348, -0.82547615870255941, -0.51164747886968875,
              -0.56479760657112332, -0.68772870891977456),
    upper = c(1.0674853924885599, 1.4529017183824393, -0.19778999495106037,
              -0.091688193058757861, 1.4277828650556965, 0.84446412711772978,
              -0.37546008544476006, -0.26452173997820455))
})

test_that("GRF route reproduces the reference build", {
  skip_on_cran()
  expect_pinned_learner(learner_call("GRF"), "{er <= 0}", 82L,
    estimate = c(0.66854351735718598, -0.003214857111298864, -0.48614052618731041,
                 -0.43838515770982189, -0.003214857111298864, -0.003214857111298864,
                 -0.43838515770982189, -0.43838515770982189),
    lower = c(0.035955515275140966, -0.24246761895568408, -0.75010899733904179,
              -0.82194322258842534, -0.1076991635291463, -0.55449626125684404,
              -0.56973697931549327, -0.65710011320592243),
    upper = c(1.301131519439231, 0.23603790473308631, -0.22217205503557916,
              -0.054827092831218435, 0.091410348600632962, 0.69610624480212213,
              -0.30524605852004649, -0.24147334513319257))
})
