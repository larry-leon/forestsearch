# Observed-selector agreement only; discovery-score contributions are unavailable.
# Run from the repository root. Native fitting uses the same thread cap as R CMD check.
Sys.setenv("_R_CHECK_LIMIT_CORES_" = "TRUE", OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
pkgload::load_all(".", quiet = TRUE)
dev <- "development_experimental"
for (file in c("mr_exp_learner_fit", "mr_exp_grf_replay"))
  source(file.path(dev, "mr_exp", paste0(file, ".R")))
native <- asNamespace("forestsearch")
fixture <- file.path(dev, "cox_s4_maxeffcons_pilot_2026-12-03", "results", "trial_01.rds")
df <- readRDS(fixture)[seq_len(180), ]
variables <- c("meno", "grade")
results <- list()
for (model in c("survival", "binary")) {
  cox <- model == "survival"
  spec <- list(outcome_type = model, effect_measure = if (cox) "HR" else "OR",
               outcome.name = if (cox) "y_sim" else "event_sim",
               event.name = if (cox) "event_sim", treat.name = "treat_sim",
               adverse_outcome = TRUE)
  actual_floor <- log(.5)
  for (gate in c(0, 1e6)) {
    args <- list(data = df, variables = variables, spec = spec, id.name = "id",
                 n.min = 30L, maxdepth = 2L, seed = 227L, dmin.grf = gate,
                 effect_floor = actual_floor, frac.tau = .8)
    result <- do.call(mr_exp_grf_collect, args)
    public_args <- list(df.analysis = df, confounders.name = variables, outcome.name = spec$outcome.name,
        event.name = spec$event.name, treat.name = spec$treat.name, id.name = "id",
        outcome_type = model, n.min = args$n.min, frac.tau = args$frac.tau,
        dmin.grf = gate, grf_depth = args$maxdepth, is.RCT = TRUE, adverse_outcome = TRUE,
        seedit = args$seed, subgroup_method = "grf", grf_selection = "frontier", sg_focus = "eff",
        grf_select_statistic = "effect", hr.threshold = exp(actual_floor),
        parallel_args = list(plan = "sequential", workers = 1L, show_message = FALSE),
        quiet = TRUE)
    if (!cox) public_args$effect_measure <- spec$effect_measure
    native_result <- do.call(native$forestsearch, public_args)
    native_found <- !is.null(native_result$sg.harm)
    stopifnot(isTRUE(all.equal(native_result$admission$effect_floor, actual_floor)))
    failure <- tryCatch(mr_exp_learner_replay(result, NULL, NULL, NULL), error = conditionMessage)
    stopifnot(is.character(failure), grepl("Discovery contributions unavailable", failure))
    clinical <- matrix(result$fit$beta_sub, ncol = 1L)
    discovery <- matrix(result$discovery$value, ncol = 1L)
    zero <- result$selector(clinical + 0, discovery + 0)
    stopifnot(identical(zero, result$winner),
              identical(native_found, !is.na(result$winner)),
              is.null(result$discovery$Psi), startsWith(result$contribution_status, "Unavailable:"),
              identical(rownames(result$fit$Psi), as.character(df$id)),
              identical(names(result$discovery$value), names(result$candidates)))
    if (gate == 0) {
      stopifnot(native_found)
      native_rows <- which(native_result$grp.consistency$sg.harm.id == 1L)
      stopifnot(identical(native_rows, result$candidates[[zero]]),
                identical(setdiff(seq_len(nrow(df)), native_rows), result$fit$complement_members[[zero]]),
                isTRUE(all.equal(native_result$grf_res$candidates$effect, result$ledger$effect)),
                isTRUE(all.equal(native_result$grf_res$candidates$sel_effect, result$fit$beta_sub)))
      # Same observed family and estimates will recur with the real gate closed.
      open <- result
    } else {
      stopifnot(is.na(zero), identical(result$candidates, open$candidates),
                identical(result$discovery$value, open$discovery$value))
    }
    results[[length(results) + 1L]] <- data.frame(model, gate, subjects = nrow(df),
        candidates = nrow(discovery), individual_passers = sum(discovery >= gate),
        native_found = native_found, winner_discovery = if (is.na(zero)) NA_real_ else discovery[zero, 1L],
        collector_winner = result$winner,
        zero_winner = zero, selected_size = if (is.na(zero)) 0L else length(result$candidates[[zero]]),
        contribution_status = result$contribution_status)
  }
}
# Controlled selector states, not a statistical model for the discoveries.
sel <- mr_exp_grf_selector(data.frame(size = c(50, 40, 30)), 0, log(1.05))
b <- c(.10, .18, -.35)
d <- c(.1, -.2, -.6)
states <- cbind(d, d - 1, d, d, d, d, d)
clinical <- cbind(b, b, b, c(.27, .1, -.35), -abs(b), c(NA, NA, NA), rep(.3, 3))
expected <- c(2L, NA_integer_, 2L, 1L, NA_integer_, 1L, 1L)
stopifnot(identical(sel(clinical, states), expected),
          sel(matrix(b, ncol = 1L), matrix(c(0,-1,-2), ncol = 1L)) == 2L)
out <- file.path(dev, "joint_replay_2026-12-03", "results")
write.csv(do.call(rbind, results), file.path(out, "grf_native.csv"), row.names = FALSE)
write.csv(data.frame(state = c("open", "closed", "reopened", "clinical_change",
  "no_clinical_passers", "no_clinical_fits", "tie"), winner = expected),
  file.path(out, "grf_selector.csv"), row.names = FALSE)
print(do.call(rbind, results), row.names = FALSE)
cat("GRF observed/zero membership agreement and controlled selector cases passed.\n")
