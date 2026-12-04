# One observed-data fixture, with three distinct Gaussian subject banks.
pkgload::load_all(".", quiet = TRUE)
dev <- "development_experimental"
study <- file.path(dev, "joint_replay_2026-12-03")
for (module in c("mr_exp_mr_calibration", "mr_exp_blocked_calibration",
                 "mr_exp_forest_identifier", "mr_exp_learner_fit",
                 "mr_exp_dina_cox_replay", "mr_exp_dina_replay")) {
  source(file.path(dev, "mr_exp", paste0(module, ".R")))
}
fixture <- file.path(dev, "cox_s4_maxeffcons_pilot_2026-12-03/results/trial_01.rds")
data <- readRDS(fixture)[seq_len(180L), ]
data$x1 <- as.integer(data$age >= 55)
data$x2 <- as.integer(data$pgr >= 50)
variables <- c("x1", "x2")
spec <- list(outcome_type = "survival", effect_measure = "HR", outcome.name = "y_sim",
             treat.name = "treat_sim", event.name = "event_sim", adverse_outcome = TRUE)
args <- list(cens_type = "unknown", n_folds = 2L, seed = 87L, max_depth = 2L,
             select_statistic = "effect")
collected <- mr_exp_dina_collect(data, variables, spec, "id", 25L, hr.threshold = 1,
                                 dina_args = args)
stopifnot(!is.null(collected$discovery$Psi))
ref <- asNamespace("forestsearch")$.forestsearch_dina_select(
  df = data, df.test = NULL, df.predict = NULL, confounders.name = variables,
  outcome.name = spec$outcome.name, event.name = spec$event.name, treat.name = spec$treat.name,
  id.name = "id", outcome_type = "survival", hr.threshold = 1, n.min = 25L, sg_focus = "hr",
  selection_rule = "neighborhood", effect_neighborhood = .10, dina_args = args,
  dina_res = NULL, seedit = 87L, details = FALSE, effect_measure = "HR", adverse_outcome = TRUE,
  admission = asNamespace("forestsearch")$.fs_resolve_admission("hr", "dina", 0))
fit <- collected$fit
disc <- collected$discovery
h <- collected$winner
ids <- as.character(data$id)
g <- seq_along(fit$candidates)
native_members <- which(ref$grp.consistency$sg.harm.id == 1L)
native_rule <- ref$grp.consistency$out_sg
row <- collected$ledger[h, , drop = FALSE]
stopifnot(isTRUE(ref$found), identical(fit$candidates[[h]], native_members),
          identical(fit$complement_members[[h]], setdiff(seq_along(ids), native_members)),
          identical(native_rule$covariate, as.character(na.omit(c(row$v1, row$v2)))),
          identical(native_rule$direction, as.character(na.omit(c(row$d1, row$d2)))),
          identical(native_rule$threshold, as.numeric(na.omit(c(row$c1, row$c2)))),
          identical(rownames(disc$Psi), ids))
n <- length(ids)
set.seed(144L)
bank <- function(draws) matrix(rnorm(n * draws), n, dimnames = list(ids, NULL))
observed <- bank(128L)
outer <- bank(96L)
inner <- bank(80L)
out <- mr_exp_learner_replay(collected, observed, outer, inner, keep_winners = TRUE)

# Rebuild the max clinical effect among discovery qualifiers for each state
# directly. In this fixture all G subgroup reporting fits exist. Some induced
# complement fits are structurally absent for whole-sample rules.
stopifnot(all(is.finite(fit$rank_beta)), all(is.finite(fit$beta_sub)))
pick <- function(beta, score) {
  eligible <- which(score >= 0 & beta >= 0)
  if (!length(eligible)) return(NA_integer_)
  eligible[which.max(beta[eligible])]
}
delta <- function(xi) list(clinical = crossprod(fit$Psi[, g, drop = FALSE], xi),
                           discovery = crossprod(disc$Psi, xi))
reselect <- function(beta, score, d) {
  vapply(seq_len(ncol(d$discovery)), function(b) {
    pick(beta + d$clinical[, b], score + d$discovery[, b])
  }, integer(1))
}
zero <- matrix(0, n, 1L)
stopifnot(out$winner == h, reselect(fit$beta_sub, disc$value, delta(zero)) == h)
first <- delta(outer)
within <- delta(inner)
obs_h <- reselect(fit$beta_sub, disc$value, delta(observed))
parent <- reselect(fit$beta_sub, disc$value, first)
children <- vapply(seq_len(ncol(outer)), function(j) {
  reselect(fit$beta_sub + first$clinical[, j], disc$value + first$discovery[, j], within)
}, integer(ncol(inner)))
stopifnot(identical(unname(parent), unname(out$states$selected_index)),
          identical(unname(children), unname(attr(out$states, "inner_winners"))),
          identical(unname(obs_h), as.integer(attr(out$observed, "inner_winners"))))
# Both the child-selected increment and the fixed parent increment must exist.
available <- function(parent, children, beta) {
  if (is.na(parent)) return(NA_integer_)
  sum(is.finite(beta[parent]) & is.finite(beta[children]))
}
for (tar in c("sub", "comp")) {
  beta <- fit[[paste0("beta_", tar)]]
  field <- paste0("n_inner_", tar)
  expected <- vapply(seq_along(parent), function(j) available(parent[j], children[, j], beta),
                     integer(1))
  stopifnot(out$observed[[field]] == available(h, obs_h, beta),
            all.equal(expected, out$states[[field]], check.attributes = FALSE) == TRUE)
}
flags <- c("lower_95", "upper_95", "lower_95_two_sided", "upper_95_two_sided")
av <- out$availability
ordinary <- mr_exp_ordinary_roots(fit, out$states)
for (field in flags) stopifnot(identical(av[[field]], is.finite(out$intervals[[field]])))
for (target in c("selected", "complement")) {
  ij <- if (target == "selected") out$states$T_sub else out$states$T_comp
  counts <- av$usable_roots[av$target == target & av$method == "Nested MR calibrated IJ"]
  stopifnot(counts == sum(is.finite(ij)), counts > 0,
            av$usable_roots[av$target == target & av$method == "Ordinary robust-SE MR"] ==
              sum(is.finite(ordinary[[target]])))
}
rejected <- which(disc$value < 0)
eligible_parent <- !is.na(parent)
inner_used <- children[, eligible_parent, drop = FALSE]
rec <- data.frame(n = n, candidates = length(g), discovery_qualified = sum(disc$value >= 0),
                  native_winner = h, selected_size = length(native_members),
                  complement_size = n - length(native_members),
                  observed_draws = ncol(observed), outer_draws = ncol(outer), inner_draws = ncol(inner),
                  observed_selected_usable = out$observed$n_inner_sub,
                  observed_complement_usable = out$observed$n_inner_comp,
                  outer_winner_changed = sum(parent != h, na.rm = TRUE),
                  outer_no_winner = sum(!eligible_parent),
                  outer_discovery_reentries = sum(parent %in% rejected),
                  nested_no_winner_at_selected_parents = sum(is.na(inner_used)),
                  nested_discovery_reentries_at_selected_parents = sum(inner_used %in% rejected),
                  parents_with_unequal_usable_counts = sum(out$states$n_inner_sub !=
                                                         out$states$n_inner_comp, na.rm = TRUE))
stopifnot(rec$outer_winner_changed > 0L, rec$outer_no_winner > 0L,
          rec$outer_discovery_reentries > 0L, rec$parents_with_unequal_usable_counts > 0L,
          any(!av$lower_95), any(av$lower_95))
# A distinct high-floor observed analysis must return no intervals.
none <- mr_exp_dina_collect(data, variables, spec, "id", 25L, hr.threshold = 1e6, dina_args = args)
no_result <- mr_exp_learner_replay(none, observed, outer, inner)
stopifnot(is.na(none$winner), identical(no_result$status, "no_observed_winner"),
          nrow(no_result$availability) == 0L)
# Diagnostic, deliberately sparse banks. The observation still has two finite
# MR centers. No inner draw returns a winner at the zero-perturbation parents.
failed_draw <- which(is.na(obs_h))[1L]
stopifnot(!is.na(failed_draw))
sparse <- mr_exp_learner_replay(collected, observed, matrix(0, n, 20L),
                               observed[, rep(failed_draw, 2L), drop = FALSE])
calibrated <- sparse$availability$method %in% c("Nested MR calibrated IJ", "Ordinary robust-SE MR")
stopifnot(sparse$status == "ok", all(sparse$availability$usable_roots[calibrated] == 0L),
          !any(as.matrix(sparse$availability[calibrated, flags])),
          all(sparse$availability$lower_95[sparse$availability$method == "Naive unadjusted"]))
outdir <- file.path(study, "results")
write.csv(rec, file.path(outdir, "cox_dina_pipeline.csv"), row.names = FALSE)
write.csv(av, file.path(outdir, "cox_dina_availability.csv"), row.names = FALSE)
write.csv(out$intervals, file.path(outdir, "cox_dina_intervals.csv"), row.names = FALSE)
write.csv(out$observed, file.path(outdir, "cox_dina_observed.csv"), row.names = FALSE)
write.csv(sparse$availability, file.path(outdir, "cox_dina_sparse_availability.csv"), row.names = FALSE)
print(rec, row.names = FALSE)
print(av, row.names = FALSE)
