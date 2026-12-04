# Run from the repository root with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1.
# Constructed bank columns exercise the availability boundary deterministically.
# These matrices test the adapter's arithmetic. They do not represent sampled trials.
pkgload::load_all(".", quiet=TRUE)
source("development_experimental/mr_exp_forestsearch_ci.R")
source("development_experimental/learner_table1_2026-12-03/trial.R")
here <- "development_experimental/dina_analytic_2026-12-04/followup/results"
dir.create(here, showWarnings=FALSE, recursive=TRUE)
save_table <- function(x, name) write.csv(x, file.path(here, name), row.names=FALSE, na="")
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(112623L)
data <- learner_table1_generate(0L, .Random.seed)$observed
args <- learner_table1_args(data, "DINA", learner_table1_seeds(0L, 1L, "DINA"))
args$mr_inference_args$return_reselection <- TRUE
args$calibration <- list(outer_draws=40L, inner_draws=32L, seed=709L)
initial <- do.call(mr_exp_forestsearch_ci, args)
fit <- initial$calibration$fit
G <- length(fit$beta_sub)
h <- initial$analysis$mr_inference$selected_index
whole <- which(fit$sizes == nrow(data))[1L]
stopifnot(G > 1L, fit$sizes[h] < nrow(data), is.finite(fit$beta_comp[h]), is.na(fit$beta_comp[whole]))
# This linear solve constructs subject multipliers for the fixture only.
# Native selection and both calibration layers retain every original ordered row.
unique_members <- !duplicated(lapply(fit$candidates, sort))
B <- fit$Psi[, which(unique_members), drop=FALSE]
direction <- function(increment) as.vector(B %*% solve(crossprod(B), increment))
whole_only <- direction(ifelse(fit$sizes[unique_members] == nrow(data), 20, 0))
no_winner <- direction(rep(-25, ncol(B)))
observed_zero <- outer(whole_only, seq(.9, 1.1, length.out=24L))
observed_one <- observed_zero
observed_one[, 1L] <- 0
set.seed(7319L)
outer_bank <- matrix(rnorm(nrow(data)*40L), nrow(data))
inner_bank <- matrix(rnorm(nrow(data)*32L), nrow(data))
outer_bank[, 1L] <- whole_only
outer_bank[, 2L] <- no_winner
inner_bank[, 1L] <- whole_only
inner_bank[, 2L] <- no_winner
control <- list(star=outer_bank, inner=inner_bank, keep_winners=TRUE)
# Reuse the observed learner selection and refit native MR with each explicit bank.
discovery <- initial$analysis
discovery[["mr_inference"]] <- NULL
args$mr_inference_args$draws <- 24L
with_bank <- function(bank) mr_exp_forestsearch_ci(discovery, mr_inference_args=args$mr_inference_args,
  calibration=c(control, list(observed_bank=bank)))
zero <- with_bank(observed_zero)
one <- with_bank(observed_one)
engine <- environment(mr_exp_forestsearch_ci)
strict_target <- function(x, target, methods) {
  x$intervals[x$intervals$target == target & x$intervals$method %in% methods, , drop=FALSE]
}
guarded <- c("calibrated_ij", "calibrated_ordinary")
summary_rows <- parent_rows <- list()
for (scenario in c("zero", "one")) {
  z <- get(scenario)
  obs <- z$calibration$observed
  mr <- z$analysis[["mr_inference"]]
  comp <- mr$complement
  sub_iv <- strict_target(z, "selected", guarded)
  cp_iv <- strict_target(z, "complement", guarded)
  pc <- z$calibration$parent_counts
  for (j in seq_len(nrow(z$calibration$intervals))) {
    row <- z$calibration$intervals[j, ]
    parents <- pc[pc$target == row$target & pc$method == row$method, ]
    stopifnot(sum(parents$Freq) == row$outer_draws,
              sum(parents$Freq[parents$root_status == "finite root"]) == row$usable_roots)
  }
  cp_native <- strict_target(z, "complement", c("Naive unadjusted", "Original normal MR-IJ"))
  count <- as.integer(scenario == "one")
  stopifnot(comp$debiased$ij_draws == count, obs$n_inner_comp == count,
    mr$debiased$ij_draws == 24L, obs$n_inner_sub == 24L, all(cp_iv$observed_usable == count),
    all(cp_iv$observed_ij_source == "wald_fallback"), all(sub_iv$observed_ij_source == obs$ij_sub_source),
    all(sub_iv$observed_usable == 24L), all(sub_iv$available), all(cp_native$available),
    all(cp_iv$usable_roots > 0L), all(cp_iv$available == (count > 0L)),
    all(is.finite(cp_iv$lower_95) == (count > 0L)),
    identical(comp$debiased$ij_source, "wald_fallback"),
    isTRUE(all.equal(comp$debiased$se_ij_two_term, comp$debiased$se_wald)),
    all(is.finite(cp_native$lower_95)), all(is.finite(cp_native$estimate)))
  if (count == 0L) stopifnot(all(grepl("zero usable", cp_iv$reason, fixed=TRUE)),
    !is.finite(comp$selection_bias), !is.finite(comp$fixed_bias),
    identical(comp$naive$est, comp$debiased$est))
  # On the one usable zero-increment column both target corrections exist.
  if (count == 1L) stopifnot(comp$selection_bias == 0, comp$fixed_bias == 0,
    all(is.na(cp_iv$reason)))
  iv <- z$intervals
  iv$scenario <- scenario
  iv$observed_ij_source <- ifelse(iv$target=="selected", obs$ij_sub_source, obs$ij_comp_source)
  summary_rows[[scenario]] <- iv
  parent_rows[[scenario]] <- cbind(scenario, z$calibration$parent_counts)
}
stopifnot(identical(zero$calibration$states, one$calibration$states),
  identical(zero$calibration$bank_sizes, c(observed=24L,outer=40L,inner=32L)))
save_table(do.call(rbind, summary_rows), "availability_fixture.csv")
save_table(do.call(rbind, parent_rows), "availability_parent_counts.csv")
# Saved fits may lack the count. Verified replay, or stored complete winner
# identities plus each complement's fitted-coordinate status, can recover it.
legacy <- zero$analysis
legacy$mr_inference$complement$debiased$ij_draws <- NA_integer_
recovered <- mr_exp_forestsearch_ci(legacy, calibration=c(control, list(observed_bank=observed_zero)))
iv <- strict_target(recovered, "complement", guarded)
stopifnot(all(iv$observed_usable == 0L), all(grepl("zero usable", iv$reason, fixed=TRUE)))
ref <- engine$mr_exp_native_from_fit(legacy, observed_bank=observed_zero)
inputs <- c(ref$context[c("df", "candidates", "spec", "selected_members", "admission", "mr_inference_args")],
  list(mr=legacy$mr_inference, star=outer_bank, inner=inner_bank, subject_id=ref$subject_id))
from_winners <- do.call(engine$mr_exp_native_calibration, inputs)
inputs$mr$reselection$winner[1L] <- G+1L
invalid_winners <- do.call(engine$mr_exp_native_calibration, inputs)
inputs$mr$reselection <- NULL
unknown <- do.call(engine$mr_exp_native_calibration, inputs)
i <- unknown$intervals$target == "complement"
stopifnot(all(from_winners$intervals$observed_usable[i] == 0L),
  all(is.na(invalid_winners$intervals$observed_usable[i])), all(!invalid_winners$intervals$available[i]),
  all(is.na(unknown$intervals$observed_usable[i])), !any(unknown$intervals$available[i]),
  all(grepl("cannot be established", unknown$intervals$reason[i], fixed=TRUE)),
  all(unknown$intervals$available[!i]))
save_table(rbind(data.frame(source="verified observed bank", iv[,c("target","method","observed_usable","reason")]),
  data.frame(source="stored winners", from_winners$intervals[i,c("target","method","observed_usable","reason")]),
  data.frame(source="invalid stored winners", invalid_winners$intervals[i,c("target","method","observed_usable","reason")]),
  data.frame(source="neither retained", unknown$intervals[i,c("target","method","observed_usable","reason")])),
  "availability_count_recovery.csv")

# Export projected increments, centers, norms and native blocked outputs on
# identical quantities for the independent analytic implementation's root test.
norms <- sqrt(colSums(fit$Psi^2))
centers <- c(fit$beta_sub, fit$beta_comp)
coords <- data.frame(index=seq_along(centers), candidate_index=rep(seq_len(G),2L),
  target=rep(c("selected","complement"), each=G), label=rep(fit$labels,2L),
  size=c(fit$sizes,nrow(data)-fit$sizes), center=unname(centers), ordinary_scale=unname(norms))
save_table(coords, "native_root_coordinates.csv")
increment_table <- function(bank) {
  x <- t(crossprod(fit$Psi, bank))
  colnames(x) <- paste0("q", seq_len(ncol(x)))
  data.frame(draw=seq_len(nrow(x)), x, check.names=FALSE)
}
save_table(increment_table(outer_bank), "native_root_outer_increments.csv")
save_table(increment_table(inner_bank), "native_root_inner_increments.csv")
s <- one$calibration$states
r <- engine$mr_exp_ordinary_roots(fit, s)
save_table(data.frame(draw=seq_len(nrow(s)), s[,c("selected_index","n_inner_sub","n_inner_comp","mr_sub","mr_comp")],
  root_selected=r$selected, root_complement=r$complement), "native_root_expected.csv")
# Seed sensitivity of the integration on the original unmodified Gaussian fit.
# Change only the outer/inner calibration seed at the production bank sizes.
sensitivity <- lapply(711:718, function(seed) {
  z <- mr_exp_forestsearch_ci(initial$analysis, calibration=list(
    outer_draws=500L,inner_draws=500L,seed=seed))
  iv <- z$calibration$intervals
  stopifnot(all(iv$available), all(z$calibration$bank_sizes == c(2000L,500L,500L)),
    identical(unname(z$calibration$bank_seeds), c(args$mr_inference_args$seed,seed,seed)),
    identical(z$analysis, initial$analysis))
  list(intervals=data.frame(seed, observed_seed=args$mr_inference_args$seed, observed_draws=2000L,
    outer_draws=500L, inner_draws=500L,
    iv[,c("target","method","observed_usable","observed_ij_source","usable_roots","lower_95")]),
    parents=cbind(seed, z$calibration$parent_counts))
})
save_table(do.call(rbind, lapply(sensitivity, "[[", "intervals")), "availability_fixture_seed_sensitivity.csv")
save_table(do.call(rbind, lapply(sensitivity, "[[", "parents")), "availability_fixture_seed_parents.csv")
cat("Verified observed complement 0/24 and 1/24, stored/recovered/unknown counts, two-layer fixture exports and 8 calibration seeds.\n")
