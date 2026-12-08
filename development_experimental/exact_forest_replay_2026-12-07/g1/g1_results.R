# Gate G1.2 / V5: every fs_ff_* result, computed with one build, saved for an
# identical() comparison against another build. Run in a fresh R process with
# single-threaded numerical libraries, e.g.
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 R_LIBS=<library> \
#     Rscript development_experimental/exact_forest_replay_2026-12-07/g1/g1_results.R <library> <out.rds>
# Function objects are replaced by the marker "<function>"; selectors are
# compared through their outputs on fixed coefficient states and their
# "threshold" attribute. The parallel calibration drops its parallel_dispatch
# attribute (process IDs) and must equal the sequential one.
args <- commandArgs(TRUE)
lib <- normalizePath(args[1]); out <- args[2]
.libPaths(c(lib, .libPaths()))
Sys.setenv(R_LIBS = paste(c(lib, Sys.getenv("R_LIBS")), collapse = .Platform$path.sep))
suppressPackageStartupMessages(library(forestsearch, lib.loc = lib))
stopifnot(startsWith(normalizePath(find.package("forestsearch")), lib))
# Workers must load the same build.
future::plan(future::multisession, workers = 2L)
wlib <- future::value(future::future(normalizePath(find.package("forestsearch"))))
future::plan(future::sequential)
stopifnot(startsWith(wlib, lib))

strip <- function(x) {
  if (is.function(x)) return("<function>")
  if (is.list(x)) {
    a <- attributes(x)
    x <- lapply(x, strip)
    attributes(x) <- a
  }
  x
}
drop_dispatch <- function(cal) { attr(cal$states, "parallel_dispatch") <- NULL; cal }

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(20261207L)

# ---- Fixture S: survival on survival::gbsg, >= 100 candidates --------------
g <- survival::gbsg
cuts <- list(age = c(45, 50, 55, 60), size = c(20, 25, 30, 35), nodes = c(1, 3, 5),
             pgr = c(10, 50, 100), er = c(10, 50, 100))
single <- list()
for (v in names(cuts)) for (c0 in cuts[[v]]) {
  single[[sprintf("%s<=%g", v, c0)]] <- which(g[[v]] <= c0)
  single[[sprintf("%s>%g", v, c0)]] <- which(g[[v]] > c0)
}
single[["meno=1"]] <- which(g$meno == 1); single[["meno=0"]] <- which(g$meno == 0)
single[["grade=3"]] <- which(g$grade == 3); single[["grade<3"]] <- which(g$grade < 3)
var_of <- sub("[<>=].*", "", names(single))
pairs <- list()
for (i in seq_along(single)) for (j in seq_along(single)) if (i < j && var_of[i] != var_of[j]) {
  m <- intersect(single[[i]], single[[j]])
  if (length(m) >= 60L) pairs[[paste(names(single)[i], names(single)[j], sep = " & ")]] <- m
}
famS <- c(single, pairs[seq_len(min(length(pairs), 120L))])
# One unavailable coordinate: a subgroup with a single treatment arm.
famS[["hormon=1 & age<=50 (one arm)"]] <- which(g$hormon == 1 & g$age <= 50)
specS <- list(outcome_type = "survival", effect_measure = "HR", treat.name = "hormon",
              outcome.name = "rfstime", event.name = "status", adverse_outcome = TRUE)

# ---- Fixtures C and B: simulated continuous and binary outcomes -------------
sim_glm <- function(n, type) {
  x <- data.frame(x1 = rbinom(n, 1, .4), x2 = rbinom(n, 1, .5), x3 = rbinom(n, 1, .3))
  A <- rbinom(n, 1, .5)
  eta <- 0.2 + 0.3 * x$x1 - 0.2 * x$x2 + A * (0.1 + 0.6 * x$x1 * x$x2)
  y <- if (type == "continuous") eta * 4 + rnorm(n, 0, 2) else rbinom(n, 1, plogis(eta - 0.5))
  cbind(x, A = A, Y = y)
}
glm_family <- function(d) {
  f <- list()
  for (v in c("x1", "x2", "x3")) { f[[paste0(v, "=1")]] <- which(d[[v]] == 1); f[[paste0(v, "=0")]] <- which(d[[v]] == 0) }
  f[["x1=1 & x2=1"]] <- which(d$x1 == 1 & d$x2 == 1); f[["x1=1 & x3=0"]] <- which(d$x1 == 1 & d$x3 == 0)
  f[["x2=0 & x3=1"]] <- which(d$x2 == 0 & d$x3 == 1)
  f
}
dC <- sim_glm(400, "continuous"); famC <- glm_family(dC)
specC <- list(outcome_type = "continuous", effect_measure = "MD", treat.name = "A",
              outcome.name = "Y", adverse_outcome = TRUE)
dB <- sim_glm(400, "binary"); famB <- glm_family(dB)
specB <- list(outcome_type = "binary", effect_measure = "OR", treat.name = "A",
              outcome.name = "Y", adverse_outcome = TRUE)

banks <- function(n) list(observed = matrix(rnorm(n * 2000), n, 2000),
                          star = matrix(rnorm(n * 200), n, 200), inner = matrix(rnorm(n * 200), n, 200))

run_fixture <- function(name, data, fam, spec, include_complement, bk, parallel = FALSE) {
  t0 <- proc.time()[["elapsed"]]
  fit <- fs_ff_fit(data, fam, spec, include_complement = include_complement)
  G <- length(fam)
  states <- fit$beta_sub + crossprod(ifelse(is.finite(fit$Psi[, seq_len(G)]), fit$Psi[, seq_len(G)], 0),
                                     bk$observed[, 1:500])
  sel <- list(max = fs_ff_selector_max(),
              threshold = fs_ff_selector_threshold(fit$se_sub, c_screen = 0, c_cons = 0, p_star = 0.90))
  res <- list(fit = fit, unavailable = which(!is.finite(fit$beta_sub)))
  for (s in names(sel)) {
    r <- list(states = sel[[s]](states), observed_state = sel[[s]](matrix(fit$beta_sub, ncol = 1)),
              threshold_attr = attr(sel[[s]], "threshold"))
    obs <- fs_ff_observed(fit, sel[[s]], bk$observed)
    r$observed <- obs
    if (!is.na(obs$selected_index)) {
      h <- obs$selected_index
      r$unadjusted <- fs_ff_unadjusted(fit, h)
      r$calibrate <- fs_ff_calibrate(fit, sel[[s]], bk$star, bk$inner, obs)
      r$simultaneous_observed <- fs_ff_simultaneous(fit, bk$star, observed = obs)
      r$simultaneous_selected <- fs_ff_simultaneous(fit, bk$star, selected = h)
      r$gh <- fs_ff_gh(fit, h, bk$observed)
      if (parallel) {
        par <- fs_ff_calibrate(fit, sel[[s]], bk$star, bk$inner, obs,
                               parallel_args = list(plan = "multisession", workers = 2L))
        r$parallel_had_dispatch <- !is.null(attr(par$states, "parallel_dispatch"))
        r$calibrate_parallel <- drop_dispatch(par)
        r$parallel_equals_sequential <- identical(strip(r$calibrate_parallel), strip(r$calibrate))
      }
    }
    res[[s]] <- r
  }
  message(sprintf("%-24s G = %3d  unavailable = %d  winners max/threshold = %s/%s  %.1fs", name, G,
                  length(res$unavailable), res$max$observed$selected_index,
                  res$threshold$observed$selected_index, proc.time()[["elapsed"]] - t0))
  res
}

bS <- banks(nrow(g)); bC <- banks(nrow(dC)); bB <- banks(nrow(dB))
out_list <- list(
  survival_complement = run_fixture("survival, complement", g, famS, specS, TRUE, bS, parallel = TRUE),
  survival_subgroup_only = run_fixture("survival, subgroup only", g, famS, specS, FALSE, bS),
  continuous_complement = run_fixture("continuous, complement", dC, famC, specC, TRUE, bC),
  binary_subgroup_only = run_fixture("binary, subgroup only", dB, famB, specB, FALSE, bB),
  binary_complement = run_fixture("binary, complement", dB, famB, specB, TRUE, bB))
pe <- out_list$survival_complement$threshold$parallel_equals_sequential
pm <- out_list$survival_complement$max$parallel_equals_sequential
message("parallel == sequential (threshold, max): ", pe, ", ", pm)
saveRDS(list(results = strip(out_list), family_size_survival = length(famS),
             parallel_equals_sequential = c(threshold = pe, max = pm),
             worker_library = wlib, library = lib,
             threads = Sys.getenv(c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")),
             blas = extSoftVersion()[["BLAS"]], la = La_library()), out)
message("saved ", out)
