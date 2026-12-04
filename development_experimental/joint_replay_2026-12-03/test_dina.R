# Run from the repository root. Uses the first 180 subjects of saved S4 trial 1
# for observed-data fixtures only. No population or outcome-generation input.
pkgload::load_all(".", quiet=TRUE)
dev <- "development_experimental"
for (file in c("mr_exp_learner_fit.R", "mr_exp_dina_replay.R","mr_exp_forest_identifier.R",
               "mr_exp_blocked_calibration.R","mr_exp_mr_calibration.R"))
  source(file.path(dev, "mr_exp", file))
d <- readRDS(file.path(dev, "cox_s4_maxeffcons_pilot_2026-12-03", "results", "trial_01.rds"))[1:180,]
d$x1 <- as.integer(d$age >= 55)
d$x2 <- as.integer(d$pgr >= 50)
d$log_time <- log(d$y_sim)
variables <- c("x1", "x2")
native <- asNamespace("forestsearch")
outdir <- file.path(dev, "joint_replay_2026-12-03", "results")

# Independent weighted refit of the observed-data estimator.
# Apply case weights throughout training and held-out estimating equations,
# keeping the design, folds and subgroup covariate averages fixed.
weighted_dina <- function(data, y, folds, weights, family) {
  x <- stats::model.matrix(~x1+x2, data)
  w <- data$treat_sim
  fold_est <- lapply(seq_along(folds$test), function(k) {
    tr <- folds$train[[k]]
    te <- folds$test[[k]]
    pred <- function(idx, response, model) {
      # quasibinomial with logit link has identical coefficient equations and
      # accepts noninteger case weights without a spurious data-count warning.
      b <- glm.fit(x[idx,,drop=FALSE], response[idx], weights[idx], family=model)$coefficients
      drop(x[te,,drop=FALSE] %*% b)
    }
    e <- plogis(pred(tr, w, quasibinomial()))
    if (family == "gaussian") {
      a <- e
      offset <- pred(tr, y, gaussian())
      model <- gaussian()
    } else {
      eta0 <- pred(tr[w[tr]==0], y, quasibinomial())
      eta1 <- pred(tr[w[tr]==1], y, quasibinomial())
      mu0 <- plogis(eta0)
      mu1 <- plogis(eta1)
      u <- e*mu1*(1-mu1)
      a <- u/(u + (1-e)*mu0*(1-mu0) + 1e-6)
      offset <- a*eta1 + (1-a)*eta0
      model <- quasibinomial()
    }
    glm.fit(x[te,,drop=FALSE]*(w[te]-a), y[te], weights[te], offset=offset,
            family=model, intercept=FALSE)$coefficients
  })
  colMeans(do.call(rbind, fold_est))
}

rows <- intervals <- observed <- list()
for (type in c("continuous","binary","survival")) {
  measure <- switch(type, continuous="MD", binary="OR", survival="HR")
  outcome <- switch(type, continuous="log_time", binary="event_sim", survival="y_sim")
  spec <- list(outcome_type=type, effect_measure=measure, outcome.name=outcome,
               treat.name="treat_sim", event.name=if(type=="survival") "event_sim",
               adverse_outcome=type=="survival")
  floor <- if(type=="continuous") 0 else 1
  da <- list(max_depth=2L, n_folds=2L, select_statistic="effect", seed=87L)
  collector <- mr_exp_dina_collect(d, variables, spec, "id", 25L, floor, dina_args=da)
  ref <- native$.forestsearch_dina_select(df=d, df.test=NULL, df.predict=NULL,
    confounders.name=variables, outcome.name=outcome, event.name=spec$event.name,
    treat.name="treat_sim", id.name="id", outcome_type=type, hr.threshold=floor,
    n.min=25L, sg_focus="hr", selection_rule="neighborhood", effect_neighborhood=.10,
    dina_args=da, dina_res=NULL, seedit=87L, details=FALSE, effect_measure=measure,
    adverse_outcome=spec$adverse_outcome, admission=native$.fs_resolve_admission("hr","dina",0))
  ok <- which(collector$discovery_value >= collector$discovery_floor)
  G <- length(collector$discovery_value)
  native_winner <- ref$grp.consistency$out_sg
  stopifnot(ref$found, length(ok)>0L, length(ok)<G, !is.na(collector$winner))
  winner <- collector$winner
  stopifnot(identical(which(ref$grp.consistency$sg.harm.id==1L), collector$fit$candidates[[winner]]),
            identical(collector$fit$complement_members[[winner]], setdiff(seq_len(nrow(d)), which(native_winner$mask))))
  # A membership may have multiple native rule labels. Compare the labels and
  # all clinical and discovery coordinates in native insertion order as well.
  nt <- native_winner$candidates
  lt <- collector$ledger[ok, ,drop=FALSE]
  stopifnot(identical(unname(unlist(lt[,1:6])), unname(unlist(nt[,1:6]))),
            max(abs(nt$tau_hat-lt$score)) < 1e-11,
            isTRUE(all.equal(nt$sel_effect, unname(collector$fit$rank_beta[ok]), tolerance=1e-10)))
  winrow <- collector$ledger[winner,,drop=FALSE]
  stopifnot(identical(native_winner$covariate, na.omit(c(winrow$v1,winrow$v2)) |> as.character()),
            identical(native_winner$direction, na.omit(c(winrow$d1,winrow$d2)) |> as.character()),
            identical(native_winner$threshold, na.omit(c(winrow$c1,winrow$c2)) |> as.numeric()))
  # Check the other size and band orderings, with each native tie breaker.
  for (focus in c("maxSG","minSG","hrMaxSG","hrMinSG","maxeff","maxeffCons")) {
    scorer <- mr_exp_dina_selector(collector$ledger$size, collector$discovery_floor,
                                   collector$effect_floor, type!="continuous", focus)
    selected <- scorer(matrix(collector$fit$rank_beta,ncol=1L), matrix(collector$discovery_value,ncol=1L))
    native_rank <- native$.dina_reselect_on_effect(native_winner,d,type,measure,
      "treat_sim",outcome,spec$event.name,NULL,NULL,spec$adverse_outcome,
      focus,"neighborhood",.10,list(effect_floor=collector$effect_floor))
    entry <- collector$ledger[selected,,drop=FALSE]
    stopifnot(identical(native_rank$covariate, as.character(na.omit(c(entry$v1,entry$v2)))),
              identical(native_rank$direction, as.character(na.omit(c(entry$d1,entry$d2)))),
              identical(native_rank$threshold, as.numeric(na.omit(c(entry$c1,entry$c2)))))
  }
  state <- matrix(collector$discovery_value, ncol=1L)
  clinical <- matrix(collector$fit$rank_beta, ncol=1L)
  zero <- matrix(0, nrow(d), 1L)
  err <- native_diff <- reentries <- finite_roots <- endpoints <- NA_real_
  if (type != "survival") {
    stopifnot(!is.null(collector$discovery))
    disc <- collector$discovery
    stopifnot(identical(rownames(disc$Psi), as.character(d$id)),
      identical(colnames(disc$Psi), names(collector$discovery_value)))
    clinical <- clinical + crossprod(collector$fit$Psi[,seq_len(G),drop=FALSE],zero)
    state <- state + crossprod(disc$Psi, zero)
    # Every subject direction is checked by central differences from refits.
    h <- .0001
    weights <- rep(1,nrow(d))
    family <- collector$learner$family
    refit <- function(i, delta) {
      wt <- weights
      wt[i] <- wt[i]+delta
      weighted_dina(d, d[[outcome]], collector$folds, wt, family)
    }
    base <- weighted_dina(d, d[[outcome]], collector$folds, weights, family)
    native_diff <- max(abs(base-stats::coef(collector$learner)))
    D <- t(vapply(seq_len(nrow(d)), function(i) (refit(i,h)-refit(i,-h))/(2*h), numeric(3L)))
    means <- vapply(collector$fit$candidates, function(ix)
      c(1,colMeans(d[ix,variables,drop=FALSE])),numeric(3))
    err <- max(abs(collector$orientation*D %*% means-disc$Psi))
    stopifnot(native_diff < 1e-8, err < 1e-6, max(abs(colSums(disc$Psi))) < 1e-7)
    # Gaussian linearization of this fitted discovery quantity. A winner
    # absent from the observed qualifying set exercises genuine re-entry.
    set.seed(144)
    bank <- matrix(rnorm(nrow(d)*160), nrow(d))
    choices <- collector$selector(collector$fit$beta_sub +
      crossprod(collector$fit$Psi[,seq_len(G),drop=FALSE], bank),
      disc$value + crossprod(disc$Psi,bank))
    reentries <- sum(choices %in% setdiff(seq_len(G),ok))
    result <- mr_exp_learner_replay(collector, bank[,1:32,drop=FALSE],bank[,33:96,drop=FALSE],
                                    bank[,97:128,drop=FALSE], keep_winners=TRUE)
    intervals[[type]] <- data.frame(model=type, selected_rule=winner, result$intervals)
    observed[[type]] <- data.frame(model=type, discovery_floor=collector$discovery_floor,
                                   clinical_floor=collector$effect_floor, result$observed)
    finite_roots <- sum(is.finite(result$states$T_sub) & is.finite(result$states$T_comp))
    endpoints <- sum(is.finite(result$intervals$lower_95))
    stopifnot(result$status == "ok", result$winner == winner, finite_roots >= 20L,
              nrow(result$intervals)==12L, endpoints >= 6L)
  } else {
    blocked <- tryCatch(mr_exp_learner_replay(collector,zero,zero,zero), error=conditionMessage)
    stopifnot(is.null(collector$discovery), grepl("Discovery contributions unavailable", blocked))
  }
  stopifnot(identical(collector$selector(clinical,state), winner))
  rows[[type]] <- data.frame(model=type,n=nrow(d),family=G,qualified=length(ok),
    observed_winner=winner,zero_winner=collector$selector(clinical,state),
    winner_subjects=length(collector$fit$candidates[[winner]]),
    discovery_contributions=!is.null(collector$discovery),
    native_beta_max_error=native_diff,case_weight_max_error=err,
    gaussian_bank_reentries=reentries, outer_states_both_roots=finite_roots,
    finite_lower_endpoints=endpoints)
}
# Exercise the native rule when every qualifying clinical fit fails, then
# the empty-admission case, threshold equality and stable tie order.
s <- mr_exp_dina_selector(c(10,20), discovery_floor=0, effect_floor=.5)
z <- s(cbind(c(NA,NA),c(.4,.3),c(.5,.5),c(5,4),c(5,4)),
       cbind(c(.2,.4),c(.2,.4),c(0,.4),c(-1,.1),c(.2,.1)))
stopifnot(identical(z,c(2L,NA_integer_,1L,2L,1L)))
df <- do.call(rbind,rows)
stopifnot(sum(df$gaussian_bank_reentries,na.rm=TRUE)>0)
write.csv(df,file.path(outdir,"dina_checks.csv"),row.names=FALSE)
write.csv(do.call(rbind,intervals),file.path(outdir,"dina_intervals.csv"),row.names=FALSE)
write.csv(do.call(rbind,observed),file.path(outdir,"dina_observed.csv"),row.names=FALSE)
print(df, digits=4)
