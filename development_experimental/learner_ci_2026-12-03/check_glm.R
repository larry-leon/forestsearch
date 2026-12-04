# Public native/experimental agreement on binary, continuous and count analyses.
# From the repository root: Rscript --vanilla development_experimental/learner_ci_2026-12-03/check_glm.R
Sys.setenv("_R_CHECK_LIMIT_CORES_"="TRUE", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
pkgload::load_all(".", quiet=TRUE)
source("development_experimental/mr_exp_forestsearch_ci.R")
study <- "development_experimental/learner_ci_2026-12-03"
source(file.path(study, "examples.R"))
examples <- learner_ci_examples()
methods <- c("calibrated_ij","calibrated_ordinary")
checks <- list()
fixture <- readRDS("development_experimental/cox_s4_maxeffcons_pilot_2026-12-03/results/trial_01.rds")
for (learner in c("dina","grf")) {
  for (outcome in c("binary","continuous","count")) {
    args <- examples[[learner]]
    args$event.name <- NULL
    args$df.analysis$log_time <- log(args$df.analysis$y_sim)
    args$outcome_type <- outcome
    args$outcome.name <- switch(outcome, binary="event_sim", continuous="log_time", count="nodes")
    args$effect_measure <- switch(outcome, binary="OR", continuous="MD", count="IRR")
    args$adverse_outcome <- learner=="grf" || outcome=="count"
    args$hr.threshold <- switch(outcome, binary=1, continuous=0, count=.5)
    if (outcome=="count") {
      # Computational IRR example only. The saved node count is treated as a
      # response, with a positive, varying fixture exposure. DINA's native
      # discovery fit uses counts; the clinical MR refit uses the exposure.
      i <- match(args$df.analysis$id, fixture$id)
      args$df.analysis$nodes <- fixture$nodes[i]
      args$df.analysis$exposure <- 1 + args$df.analysis$age55/4
      args$offset.name <- "exposure"
    }
    if (learner=="dina") args$dina_args$cens_type <- NULL
    if (learner=="grf") args$frac.tau <- NULL
    options <- args$mr_inference_args
    options$draws <- 96L
    options$ci_method <- if (learner=="dina") "wald" else "ij"
    options$ij_residual <- if (learner=="grf") "winner_floor" else "two_term"
    args$mr_inference_args <- options
    args$mr_inference <- TRUE
    native <- do.call(forestsearch::forestsearch, args)
    run <- do.call(mr_exp_forestsearch_ci, c(args, list(
      calibration=list(outer_draws=48L, inner_draws=32L, seed=911L))))
    mr <- native$mr_inference
    stopifnot(!is.null(mr$debiased), nrow(run$calibration$observed)==1L,
              identical(mr$reselection$winner, run$analysis$mr_inference$reselection$winner),
              identical(which(native$grp.consistency$sg.harm.id==1L), run$members$selected),
              identical(setdiff(seq_len(nrow(args$df.analysis)),run$members$selected),run$members$complement))
    for (target in c("selected","complement")) {
      ref <- if (target=="selected") mr else mr$complement
      suffix <- if (target=="selected") "sub" else "comp"
      to_work <- if (mr$log_scale) log else identity
      orig <- run$intervals[run$intervals$target==target &
                              run$intervals$method=="Original normal MR-IJ",]
      new <- run$intervals[run$intervals$target==target & run$intervals$method %in% methods,]
      expected_point <- to_work(ref$debiased$est)
      expected_original <- expected_point + qnorm(c(.025,.975))*ref$debiased$se_ij_two_term
      observed <- run$calibration$observed
      err <- abs(c(observed[[paste0("mr_",suffix)]]-expected_point,
                   observed[[paste0("bias_",suffix,"_selection")]]-ref$selection_bias,
                   observed[[paste0("bias_",suffix,"_fixed")]]-ref$fixed_bias,
                   observed[[paste0("ij_",suffix,"_se")]]-ref$debiased$se_ij_two_term))
      error_ij <- max(abs(c(orig$lower_95_two_sided,orig$upper_95_two_sided)-expected_original))
      selected_method <- if (options$ci_method=="wald") "Native MR Wald" else "Native MR-IJ winner_floor"
      native_rows <- run$intervals[run$intervals$method==selected_method & run$intervals$target==target,]
      stopifnot(nrow(orig)==1L, nrow(new)==2L, all(new$available), all(is.na(new$reason)),
                all(new$usable_roots>0L), max(err)<1e-10, error_ij<1e-10, nrow(native_rows)==1L)
      reported_error <- max(abs(c(native_rows$lower_95_two_sided,native_rows$upper_95_two_sided) -
                                  to_work(c(ref$debiased$lower,ref$debiased$upper))))
      stopifnot(reported_error<1e-10)
      checks[[length(checks)+1L]] <- data.frame(
        learner, outcome, adverse=args$adverse_outcome, native_ci=options$ci_method,
        native_ij_residual=options$ij_residual, selected_rule=mr$selected_label,
        target, size=length(run$members[[target]]), observed_usable=ref$debiased$ij_draws,
        observed_draws=options$draws, inner_draws=32L, native_mr=expected_point,
        max_mr_ij_parity_error=max(err), original_ij_limits_error=error_ij,
        native_reported_limits_error=reported_error, new[,c("method","estimate","lower_95_two_sided",
          "upper_95_two_sided","usable_roots","outer_draws","available")], row.names=NULL)
    }
  }
}
tab <- do.call(rbind, checks)
write.csv(tab, file.path(study,"results","glm_checks.csv"),row.names=FALSE)
print(tab[,c("learner","outcome","target","method","max_mr_ij_parity_error","usable_roots")], row.names=FALSE)

# Legacy-format diagnostic. Its selected target retains only a winner-floor
# IJ scale, while its complement retains the explicit original two-term scale.
legacy <- native
legacy$mr_inference$debiased$se_ij_two_term <- NULL
legacy_fit <- mr_exp_forestsearch_ci(legacy, calibration=list(outer_draws=48L, inner_draws=32L, seed=911L))
rows <- subset(legacy_fit$intervals, method %in% c(methods, "Original normal MR-IJ", "Native MR-IJ winner_floor"))
original <- native$mr_inference$debiased$se_ij_two_term
recovered <- legacy_fit$calibration$recovered_ij_scale
intact <- subset(run$intervals, method %in% c(methods, "Original normal MR-IJ", "Native MR-IJ winner_floor"))
endpoints <- c("lower_95","upper_95","lower_95_two_sided","upper_95_two_sided")
stopifnot(identical(legacy_fit$analysis,legacy), all(rows$available), all(is.na(rows$reason)),
          abs(recovered["selected"]-original)<1e-10, is.na(recovered["complement"]),
          abs(original-native$mr_inference$debiased$se_ij_winner_floor)>1e-6,
          identical(rows$method, intact$method), identical(rows$target, intact$target),
          max(abs(as.matrix(rows[endpoints])-as.matrix(intact[endpoints])))<1e-10)
rows$ij_scale_source <- legacy_fit$calibration$ij_scale_source[rows$target]
rows$native_original_ij_se <- ifelse(rows$target=="selected",original,
                                    native$mr_inference$complement$debiased$se_ij_two_term)
rows$recovered_ij_se <- unname(recovered[rows$target])
write.csv(rows, file.path(study,"results","glm_saved_ij.csv"),row.names=FALSE)
