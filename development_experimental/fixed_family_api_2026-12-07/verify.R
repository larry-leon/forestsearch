# Acceptance checks C1-C8 for the fixed-family MR functions F1-F7
# (dev/tasks/TASK_fs_mr_fixed_family_F1-F7_2026-12-07.md, Phase 3).
#
# Run from the repository root against a built and installed package:
#   Rscript development_experimental/fixed_family_api_2026-12-07/verify.R <library>
# where <library> holds forestsearch installed from `R CMD build` of this tree.
# Every check stops on failure. Results go to results/checks.csv.
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L, dir.exists(args[1]))
.libPaths(c(normalizePath(args[1]), .libPaths()))
library(forestsearch)
stopifnot(startsWith(normalizePath(find.package("forestsearch")), normalizePath(args[1])))
here <- "development_experimental/fixed_family_api_2026-12-07"
stopifnot(dir.exists(here))
out <- file.path(here, "results")
dir.create(out, showWarnings = FALSE)
E <- environment(forestsearch::mr_exp_forestsearch_ci)
ref <- new.env()
sys.source("development_experimental/cox_six_screened_2026-12-03/clinical.R", envir = ref)

checks <- list()
record <- function(check, fixture, test, pass, max_abs_diff = NA_real_, criterion = "identical()") {
  checks[[length(checks) + 1L]] <<- data.frame(check, fixture, test, criterion,
    max_abs_diff = max_abs_diff, pass = isTRUE(pass), stringsAsFactors = FALSE)
  message(sprintf("%-3s %-8s %-55s %s", check, fixture, test, if (isTRUE(pass)) "PASS" else "FAIL"))
  if (!isTRUE(pass)) {
    write.csv(do.call(rbind, checks), file.path(out, "checks.csv"), row.names = FALSE)
    stop("Gate G3: ", check, " failed (", fixture, ": ", test, ")", call. = FALSE)
  }
}
diff_of <- function(x, y) {
  x <- as.numeric(unlist(x)); y <- as.numeric(unlist(y))
  stopifnot(length(x) == length(y), identical(is.na(x), is.na(y)))
  if (!any(!is.na(x))) return(0)
  max(abs(x - y), na.rm = TRUE)
}
ends <- c("lower_95", "upper_95", "lower_95_two_sided", "upper_95_two_sided")

# ---- Fixtures ---------------------------------------------------------------
# Table 1 design (v15 lines 272-275): n = 400, strata (1,1),(1,0),(0,1),(0,0) of
# sizes 20/40/80/260, 1:1 within strata, sigma = 10, gamma = (8,2,3,1) at k = 0.
table1 <- function() {
  j <- rep(1:4, c(20, 40, 80, 260))
  A <- unlist(lapply(c(20, 40, 80, 260), function(n) sample(rep(0:1, each = n / 2))))
  Y <- A * c(8, 2, 3, 1)[j] + rnorm(400, 0, 10)
  data.frame(x1 = as.integer(j <= 2), x2 = as.integer(j %in% c(1, 3)), A, Y)
}
# Table 2 design: cox_six_screened_2026-12-03/run.R lines 8-15 with k = 0.
delta <- rbind(c(.8, .21337017, .74531939, .1), c(.8, .21337017, .3, .1), c(.8, .73678881, .3, .1))
table2 <- function(k = 0L) {
  j <- rep(1:4, c(20, 40, 80, 260))
  A <- unlist(lapply(c(20, 40, 80, 260), function(n) sample(rep(0:1, each = n / 2))))
  T <- rexp(400, .035 * exp(A * delta[k + 2, j])); C <- rexp(400, .025)
  data.frame(x1 = as.integer(j <= 2), x2 = as.integer(j %in% c(1, 3)), A,
             time = pmin(T, C), event = as.integer(T <= C))
}
spec1 <- list(outcome_type = "continuous", effect_measure = "MD", treat.name = "A",
              outcome.name = "Y", adverse_outcome = TRUE)
spec2 <- list(outcome_type = "survival", effect_measure = "HR", treat.name = "A",
              outcome.name = "time", event.name = "event", adverse_outcome = TRUE)
fam1 <- function(df) list(g1 = which(df$x1 == 1), g2 = which(df$x2 == 1))
bank <- function(m) matrix(rnorm(400 * m), 400, m)

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(20261207)
d1 <- table1()
# Draw Table 2 trials until the fixed-threshold screen selects a subgroup.
for (attempt in 1:50) {
  d2 <- table2(0L)
  f2 <- fs_ff_fit(d2, ref$six_family(d2), spec2)
  s2 <- fs_ff_selector_threshold(f2$se_sub, c_screen = -Inf, c_cons = 0, p_star = 0.90)
  if (!is.na(s2(matrix(f2$beta_sub, ncol = 1L)))) break
}
stopifnot(!is.na(s2(matrix(f2$beta_sub, ncol = 1L))))
message("Table 2 fixture: attempt ", attempt)
obs <- bank(200); star <- bank(50); inner <- bank(200)

# ---- C1. F1 versus private mr_exp_forest_fit -------------------------------
for (fx in list(list("table1", d1, fam1(d1), spec1), list("table2", d2, ref$six_family(d2), spec2))) {
  a <- E$mr_exp_forest_fit(fx[[2]], fx[[3]], fx[[4]])
  b <- fs_ff_fit(fx[[2]], fx[[3]], fx[[4]])
  record("C1", fx[[1]], "fs_ff_fit equals mr_exp_forest_fit (all its fields)",
         identical(a, unclass(b)[names(a)]))
  s <- fs_ff_fit(fx[[2]], fx[[3]], fx[[4]], include_complement = FALSE)
  G <- length(fx[[3]])
  record("C1", fx[[1]], "subgroup-only: subgroup block equal, complements NA",
         identical(s$beta_sub, a$beta_sub) && identical(s$se_sub, a$se_sub) &&
         identical(s$Psi[, seq_len(G)], a$Psi[, seq_len(G)]) &&
         all(is.na(s$beta_comp)) && all(is.na(s$Psi[, G + seq_len(G)])))
}
f1 <- fs_ff_fit(d1, fam1(d1), spec1, include_complement = FALSE)
f1c <- fs_ff_fit(d1, fam1(d1), spec1)

# ---- C2. F2(ii) versus six_selector; edge cases; F2(i) ---------------------
thr <- qnorm(.95) * f2$se_sub
record("C2", "table2", "threshold max{c_screen, c_cons + z se} vs qnorm(.95)*se",
       identical(attr(s2, "threshold"), thr), diff_of(attr(s2, "threshold"), thr))
six <- ref$six_selector(thr)
states <- f2$beta_sub + crossprod(f2$Psi[, 1:6], bank(2000))
record("C2", "table2", "random states (2000 perturbations)", identical(s2(states), six(states)))
wide <- matrix(rnorm(6 * 2000, 0, 2 * max(thr)), 6)
record("C2", "table2", "random states (2000 wide draws)", identical(s2(wide), six(wide)))
edge <- matrix(-Inf, 6, 5)
edge[1, 1] <- thr[1]                                   # exactly at threshold -> admitted
edge[, 2] <- thr - abs(thr) * 1e-9                     # all just below -> NA
edge[c(2, 4), 3] <- max(thr) + 1                       # tie among admitted -> first
edge[, 4] <- NA_real_; edge[5, 4] <- thr[5]            # NA states never admitted
edge[3, 5] <- thr[3]; edge[6, 5] <- thr[6] - 1e-12     # one at, one just below
want <- c(1L, NA, 2L, 5L, 3L)
record("C2", "edge", "at threshold admitted; none -> NA; ties -> first",
       identical(s2(edge), want) && identical(six(edge), want))
mx <- fs_ff_selector_max()
m <- cbind(c(1, 3, 3), c(NA, NA, NA), c(-1, NA, -2), c(5, 5, 4))
record("C2", "edge", "F2(i): argmax, first on ties, NA when none finite",
       identical(mx(m), c(2L, NA, 1L, 1L)))

# ---- C3. F3 versus fs_mr_inference (map (i), same Gaussian bank) -----------
# fs_mr_inference calls set.seed(seed) and draws its first bank as
# matrix(rnorm(n * draws), n, draws) (R/fs_mr_inference.R lines 615 and 702),
# so the same bank is reproduced exactly from the seed.
for (fx in list(list("table1", d1, fam1(d1), spec1, f1c), list("table2", d2, ref$six_family(d2), spec2, f2))) {
  fit <- fx[[5]]
  o <- fs_ff_observed(fit, mx, { set.seed(777); bank(200) })
  h <- o$selected_index
  mi <- fs_mr_inference(df = fx[[2]], candidates = fx[[3]], spec = fx[[4]],
    selected_members = fx[[3]][[h]], admission = list(effect_floor = NULL, consistency = NULL),
    reselection = "maxeff", draws = 200L, multiplier = "gaussian", include_complement = TRUE,
    ci_method = "ij", ij_residual = "two_term", seed = 777)
  w <- function(x) if (fit$log_scale) log(x) else x
  mine <- c(o$estimates$mr, o$estimates$ij_se)
  theirs <- c(w(mi$debiased$est), w(mi$complement$debiased$est), mi$debiased$se_ij, mi$complement$debiased$se_ij)
  record("C3", fx[[1]], "selected index equals fs_mr_inference",
         identical(as.integer(h), as.integer(mi$selected_index)))
  record("C3", fx[[1]], "MR estimate and IJ scale, both targets",
         isTRUE(all.equal(mine, theirs, tolerance = 1e-8, check.attributes = FALSE)),
         diff_of(mine, theirs), "all.equal(tolerance = 1e-8)")
  ci_mine <- unlist(o$intervals[o$intervals$method == "MR-IJ normal", ends])
  ci_theirs <- w(c(mi$debiased$lower, mi$debiased$upper))
  two_mine <- unlist(o$intervals[o$intervals$method == "MR-IJ normal" & o$intervals$target == "selected",
                                 c("lower_95_two_sided", "upper_95_two_sided")])
  record("C3", fx[[1]], "MR-IJ normal two-sided interval, selected",
         isTRUE(all.equal(unname(two_mine), ci_theirs, tolerance = 1e-8)),
         diff_of(two_mine, ci_theirs), "all.equal(tolerance = 1e-8)")
}

# ---- C4. F4 versus the private engine's calibrated rows --------------------
for (fx in list(list("table1", f1, mx), list("table2", f2, s2))) {
  o <- fs_ff_observed(fx[[2]], fx[[3]], obs)
  cal <- fs_ff_calibrate(fx[[2]], fx[[3]], star, inner, o)
  lay <- E$mr_exp_forest_layers(fx[[2]], fx[[3]], obs, star, inner)
  record("C4", fx[[1]], "observed MR and IJ scale equal the engine's replay",
         identical(o$estimates$mr, c(lay$observed$mr_sub, lay$observed$mr_comp)) &&
         identical(o$estimates$ij_se, c(lay$observed$ij_sub_se, lay$observed$ij_comp_se)))
  for (mm in list(c("MR-IJ calibrated", "Nested MR calibrated IJ"),
                  c("MR-SE calibrated", "Ordinary robust-SE MR"))) {
    a <- cal$intervals[cal$intervals$method == mm[1], ends]
    b <- lay$intervals[lay$intervals$method == mm[2], ends]
    record("C4", fx[[1]], paste(mm[1], "=", mm[2]),
           identical(unname(as.matrix(a)), unname(as.matrix(b))))
  }
  record("C4", fx[[1]], "counts: finite roots match engine states",
         identical(cal$counts$usable_roots_ij, c(sum(is.finite(lay$states$T_sub)),
                                                 sum(is.finite(lay$states$T_comp)))))
}

# ---- C5. F5 versus six_sim, per family -------------------------------------
sim2 <- fs_ff_simultaneous(f2, star, observed = fs_ff_observed(f2, s2, obs))
crit <- as.matrix(sim2$critical[, c("c_L", "c_U", "c_2")])
record("C5", "table2", "subgroup family: c_L, c_U, c_2 equal six_sim",
       identical(unname(crit[1, ]), ref$six_sim(f2$Psi[, 1:6], star)))
record("C5", "table2", "complement family: c_L, c_U, c_2 equal six_sim",
       identical(unname(crit[2, ]), ref$six_sim(f2$Psi[, 7:12], star)))
sim1 <- fs_ff_simultaneous(f1, star, observed = fs_ff_observed(f1, mx, obs))
record("C5", "table1", "subgroup family equals six_sim; subgroup-only complement NA",
       identical(unname(unlist(sim1$critical[1, c("c_L", "c_U", "c_2")])), ref$six_sim(f1$Psi[, 1:2], star)) &&
       identical(unname(unlist(sim1$critical[2, c("c_L", "c_U", "c_2")])), ref$six_sim(f1$Psi[, 3:4], star)) &&
       !sim1$critical$available[2])
h <- sim2$selected_index
s_ord <- sqrt(colSums(f2$Psi^2))[c(h, 6 + h)]
mr2 <- fs_ff_observed(f2, s2, obs)$estimates$mr
want <- cbind(mr2 - s_ord * crit[, 1], mr2 + s_ord * crit[, 2], mr2 - s_ord * crit[, 3], mr2 + s_ord * crit[, 3])
record("C5", "table2", "MR-simultaneous endpoints = mr -/+ s c",
       identical(unname(as.matrix(sim2$intervals[sim2$intervals$method == "MR-simultaneous", ends])), unname(want)))

# ---- C6. F6 unadjusted bounds ----------------------------------------------
u <- fs_ff_unadjusted(f2, h)
b6 <- c(f2$beta_sub[h], f2$beta_comp[h]); s6 <- c(f2$se_sub[h], f2$se_comp[h])
want <- cbind(b6 - qnorm(.95) * s6, b6 + qnorm(.95) * s6, b6 - qnorm(.975) * s6, b6 + qnorm(.975) * s6)
record("C6", "table2", "beta -/+ z0.95 s and -/+ z0.975 s, both targets",
       identical(unname(as.matrix(u[, ends])), unname(want)))

# ---- C7. F7 versus a direct transcription of eq. 2.6 -----------------------
h1 <- fs_ff_observed(f1, mx, obs)$selected_index
gh <- fs_ff_gh(f1, h1, obs)
lam <- 400^(1 / 12 - 1 / 2)
D <- t(f1$Psi[, 1:2]) %*% obs
root <- vapply(seq_len(ncol(obs)), function(b)
  max(D[, b] - lam * (f1$beta_sub[h1] - f1$beta_sub)), numeric(1))
direct <- c(lam, mean(root), f1$beta_sub[h1] - mean(root),
            f1$beta_sub[h1] - quantile(root, .95, type = 1, names = FALSE))
mine <- c(gh$lambda, gh$adjustment, gh$estimate, gh$lower_95)
record("C7", "table1", "lambda, mean root, estimate, lower bound",
       isTRUE(all.equal(mine, direct, tolerance = 1e-8)), diff_of(mine, direct),
       "all.equal(tolerance = 1e-8)")
record("C7", "table1", "roots", isTRUE(all.equal(gh$roots, root, tolerance = 1e-8)),
       diff_of(gh$roots, root), "all.equal(tolerance = 1e-8)")

# ---- C8. R/, src/, inst/ contain only new files ----------------------------
tracked <- system2("git", c("diff", "--name-status", "8f739e7b", "--", "R/", "src/", "inst/"), stdout = TRUE)
untracked <- system2("git", c("ls-files", "--others", "--exclude-standard", "--", "R/", "src/", "inst/"), stdout = TRUE)
stat <- system2("git", c("diff", "--stat", "8f739e7b", "--", "R/", "src/", "inst/"), stdout = TRUE)
writeLines(c(stat, paste("untracked:", untracked)), file.path(out, "c8_diff_stat.txt"))
record("C8", "repo", "vs 8f739e7b: only added files under R/ src/ inst/",
       all(grepl("^A\t", tracked)) && all(grepl("^R/fs_mr_fixed_family\\.R$", c(sub("^A\t", "", tracked), untracked))) &&
       length(c(tracked, untracked)) == 1L)

res <- do.call(rbind, checks)
write.csv(res, file.path(out, "checks.csv"), row.names = FALSE)
writeLines(c(sprintf("forestsearch %s from %s", packageVersion("forestsearch"), find.package("forestsearch")),
             sprintf("R %s; RNG %s", getRversion(), paste(RNGkind(), collapse = "/")),
             sprintf("Table 2 fixture attempt %d; banks observed/first-level/inner = %d/%d/%d",
                     attempt, ncol(obs), ncol(star), ncol(inner))),
           file.path(out, "session.txt"))
message(sprintf("All %d checks passed", nrow(res)))
