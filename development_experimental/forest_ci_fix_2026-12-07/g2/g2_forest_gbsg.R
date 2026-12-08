# Gate G2.4: GBSG with the Table 4 forest settings of gbsg_example("forest")
# (development_experimental/learner_ci_2026-12-03/three_method_installed_ci/examples.R),
# on the route's supported settings: stop_threshold = NULL; mr_inference and the
# MR controls ci_method / ij_residual are not passed (section 2b refuses them).
# Banks 1000 / 200 / 200, supplied, so fs_ff_simultaneous() uses the same star bank.
#   R_LIBS=<lib> Rscript .../g2_forest_gbsg.R <library> <out.csv>
args <- commandArgs(TRUE)
lib <- normalizePath(args[1]); out <- args[2]
.libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages(library(forestsearch, lib.loc = lib))
stopifnot(startsWith(normalizePath(find.package("forestsearch")), lib))
df <- survival::gbsg
df <- transform(df, id = seq_len(nrow(df)), time_months = rfstime / 30.4375,
                grade3 = ifelse(grade == "3", 1, 0))
seed <- 8316951L
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection"); set.seed(seed)
n <- nrow(df)
banks <- list(observed = matrix(rnorm(n * 1000), n), star = matrix(rnorm(n * 200), n),
              inner = matrix(rnorm(n * 200), n))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
t0 <- proc.time()[[3]]
res <- mr_exp_forestsearch_ci(df, outcome.name = "time_months", event.name = "status",
  treat.name = "hormon", id.name = "id", is.RCT = TRUE, est.scale = "hr",
  confounders.name = c("age", "meno", "size", "grade3", "nodes", "pgr", "er"),
  conf.cont_jcuts = list(er = 10, pgr = 10), conf_force = c("er <= 0", "pgr <= 0"),
  n.min = 60, d0.min = 10, d1.min = 10, maxk = 2, hr.threshold = 1,
  stop_threshold = NULL, seedit = seed, quiet = TRUE,
  subgroup_method = "consistency", sg_focus = "maxeffCons",
  consistency_method = "resample", hr.consistency = 1,
  pconsistency.threshold = 0.90, pconsistency.digits = 2,
  mr_inference_args = list(multiplier = "gaussian", draws = 1000L, seed = seed,
                           include_complement = TRUE),
  calibration = list(observed_bank = banks$observed, star = banks$star, inner = banks$inner,
                     seed = seed),
  parallel_args = list(plan = "sequential", workers = 1L, show_message = FALSE))
elapsed <- proc.time()[[3]] - t0
sim <- fs_ff_simultaneous(res, banks$star)
fam <- res$calibration$family
win <- res$calibration$winner
rule <- paste(res$analysis$sg.harm, collapse = " & ")
iv <- res$intervals[, c("target", "method", "estimate", "lower_95_two_sided", "upper_95_two_sided", "available")]
sv <- sim$intervals
sv$available <- is.finite(sv$lower_95_two_sided) & is.finite(sv$upper_95_two_sided)
iv <- rbind(iv, sv[, names(iv)])
write.csv(iv, out, row.names = FALSE)
write.csv(fam$diagnosis, sub("\\.csv$", "_diagnosis.csv", out), row.names = FALSE)
print(fam$diagnosis); print(iv)
ok <- c(family = fam$family_size == 1410L,
        winner = identical(rule, "{er <= 0} & {size <= 35}") && length(res$members$selected) == 61L,
        assertions = identical(fam$assertions$A, "passed") && identical(fam$assertions$B, "passed"),
        six_both = nrow(iv) == 12L && all(iv$available))
cat(sprintf("family %d; size-only %d; winner %s (n = %d); elapsed %.1f s\n", fam$family_size,
            fam$size_only_family_size, rule, length(res$members$selected), elapsed))
print(ok)
cat(if (all(ok)) "G2.4 PASS\n" else "G2.4 FAIL\n")
