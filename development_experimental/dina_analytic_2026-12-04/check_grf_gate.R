# One saved campaign key. Reconstruct just its GRF discovery step on the original trial.
# This checks the gate identity and the OOB remainder; it does not run a trial campaign.
source("development_experimental/learner_table1_2026-12-03/trial.R")
pkgload::load_all(".", quiet = TRUE)
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(681203L)
stream <- parallel::nextRNGStream(.Random.seed)  # k=0, ID 1 (second campaign key)
d <- learner_table1_generate(0L, stream)$observed
seed <- learner_table1_seeds(0L, 1L, "GRF")[1]
x <- as.matrix(d[c("X1", "X2")])
trial_forest <- grf::causal_forest(x, -d$Y, d$A, W.hat = rep(.5, nrow(d)),
                                  tune.parameters = "none", num.threads = 2L, seed = seed)
dr <- policytree::double_robust_scores(trial_forest)
nuisance <- grf::regression_forest(x, -d$Y, num.trees = 500L, ci.group.size = 1L,
                                    num.threads = 2L, seed = seed)
kernel <- grf::get_forest_weights(nuisance, num.threads = 2L)
pred <- -as.numeric(trial_forest$Y.hat)  # expressed on raw Y scale
stopifnot(max(abs(as.numeric(kernel %*% d$Y) - pred)) < 1e-10)
v <- 2 * d$A - 1
stratum <- interaction(d$X1, d$X2)
stopifnot(all(tapply(v, stratum, sum) == 0))
score <- 2 * v * (d$Y - pred)
stopifnot(max(abs(score - (dr[, 1] - dr[, 2]))) < 1e-10)
ns <- asNamespace("forestsearch")
rules <- rbind(ns$.grf_dr_candidates(x, dr, n_min = 60L),
               ns$.grf_dr_candidates_d2(x, dr, n_min = 60L))
cut <- function(var, dir, value) {
  if (is.na(var)) return(rep(TRUE, nrow(d)))
  if (dir == "left") x[, var] <= value else x[, var] > value
}
within_stratum <- pred - ave(pred, stratum)
# Preserve all stratum/arm/fold cell totals, hence every DINA and clinical
# coefficient, while changing individual observations seen by honest trees.
design <- read.csv("development_experimental/dina_analytic_2026-12-04/inputs/design.csv")
design <- design[design$k == 0L, ]
stopifnot(identical(design$id, d$id), identical(design$A, d$A))
cell <- interaction(stratum, d$A, design$fold)
probe <- 5 * sin(d$id) - ave(5 * sin(d$id), cell)
columns <- c("b0", "b1", "b2", "d11", "d10", "d01", "d00")
operator_error <- max(abs(crossprod(as.matrix(design[columns]), probe)))
stopifnot(operator_error < 1e-12)
second_forest <- grf::regression_forest(x, -(d$Y + probe), num.trees = 500L, ci.group.size = 1L,
                                        num.threads = 2L, seed = seed)
second_pred <- -drop(predict(second_forest)$predictions)
second_kernel <- grf::get_forest_weights(second_forest, num.threads = 2L)
kernel_change <- max(abs(second_kernel - kernel))
stopifnot(kernel_change > 1e-10, max(abs(as.numeric(second_kernel %*% (d$Y + probe)) - second_pred)) < 1e-10)
rows <- lapply(seq_len(nrow(rules)), function(j) {
  g <- rules[j, ]
  h <- cut(g$v1, g$d1, g$c1) & cut(g$v2, g$d2, g$c2)
  contrast <- mean(d$Y[h & d$A == 1L]) - mean(d$Y[h & d$A == 0L])
  r <- 2 * v * h / sum(h)
  remainder <- sum(r * pred)
  # On the observed splitting region, the full discovery row is r'(I-M).
  local <- r - as.numeric(Matrix::crossprod(kernel, r))
  stopifnot(abs(sum(local * d$Y) - g$effect) < 1e-10,
            abs(contrast - remainder - g$effect) < 1e-10,
            abs(sum(r * within_stratum) - remainder) < 1e-10)
  probe_change <- sum(r * (d$Y + probe - second_pred)) - g$effect
  data.frame(k = 0L, replicate_id = 1L, rule = j, size = sum(h), clinical = contrast,
             oob_remainder = remainder, discovery = g$effect,
             probe_discovery_change = probe_change, probe_seven_coordinate_error = operator_error,
             max_oob_kernel_change = kernel_change,
             absolute_reconstruction_error = abs(contrast - remainder - g$effect))
})
out <- do.call(rbind, rows)
stopifnot(any(abs(out$oob_remainder) > 1e-10), any(abs(out$probe_discovery_change) > 1e-10))
dest <- "development_experimental/dina_analytic_2026-12-04/results"
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
for (col in names(out)[vapply(out, is.double, logical(1))])
  out[[col]] <- sprintf("%.17g", out[[col]])
write.csv(out, file.path(dest, "grf_gate_fixture.csv"), row.names = FALSE)
print(out, row.names = FALSE)
