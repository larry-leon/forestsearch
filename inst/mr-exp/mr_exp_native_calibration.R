# Calibration of forestsearch's native learned-identifier MR estimator. The
# captured family is already the target of native MR. All clinical admission
# and ranking decisions of that MR run are replayed in every multiplier draw.
mr_exp_native_calibration_rows <- function(mr, reason, outer_draws=NA_integer_,
                                           include_complement=TRUE) {
  work <- function(target) {
    value <- target$debiased$est
    if (length(value) != 1L) return(NA_real_)
    if (isTRUE(mr$log_scale)) log(value) else value
  }
  result <- data.frame(
    target=rep(c("selected", "complement"), each=2L),
    method=rep(c("calibrated_ij", "calibrated_ordinary"), 2L),
    estimate=rep(c(work(mr), work(mr$complement)), each=2L),
    lower_95=NA_real_, upper_95=NA_real_, lower_95_two_sided=NA_real_,
    upper_95_two_sided=NA_real_, observed_usable=NA_integer_, observed_ij_source=NA_character_,
    usable_roots=NA_integer_, outer_draws=as.integer(outer_draws),
    available=FALSE, reason=as.character(reason))
  if (!include_complement)
    result$reason[result$target == "complement"] <- "Native MR excluded the complement (include_complement=FALSE)."
  result
}

# Match fs_mr_inference's first membership match or appended observed H, then
# use its assembler's exact keep mask, labels, effects and subject influences.
# Inner and outer draws can select additional complements, so fit their native
# clinical pieces once. An unestimable complement leaves its column missing.
mr_exp_native_calibration_fit <- function(df, candidates, selected_members, spec,
                                          assembled, subject_id, include_complement) {
  assemble <- getFromNamespace(".fs_mr_assemble", "forestsearch")
  if (length(candidates) && is.null(names(candidates)))
    names(candidates) <- paste0("cand", seq_along(candidates))
  if (!any(vapply(candidates, setequal, logical(1), selected_members)))
    candidates[[".selected_H"]] <- selected_members
  if (is.null(assembled)) assembled <- assemble(df, candidates, spec)
  stopifnot(length(assembled$keep) == length(candidates))
  members <- candidates[assembled$keep]
  keys <- assembled$names
  stopifnot(identical(names(members), keys), length(keys) > 0L,
            nrow(assembled$B) == nrow(df), ncol(assembled$B) == length(keys))
  complements <- lapply(members, function(ix) setdiff(seq_len(nrow(df)), ix))
  bc <- matrix(NA_real_, nrow(df), length(keys))
  estimates <- scales <- rep(NA_real_, length(keys))
  if (include_complement) {
    comp <- assemble(df, complements, spec)
    usable <- is.finite(comp$beta_hat) & colSums(!is.finite(comp$B)) == 0L
    index <- which(comp$keep)[usable]
    bc[, index] <- comp$B[, usable, drop=FALSE]
    estimates[index] <- comp$beta_hat[usable]
    scales[index] <- comp$sigma_D[usable]
  }
  psi <- cbind(assembled$B, bc)
  dimnames(psi) <- list(subject_id, c(keys, paste0(keys, "^c")))
  list(candidates=members, complement_members=complements, labels=keys,
       sizes=assembled$sizes, beta_sub=assembled$beta_hat, beta_comp=estimates,
       se_sub=assembled$sigma_D, se_comp=scales, log_scale=assembled$log_scale,
       Psi=psi, subject_id=subject_id)
}

# DINA and GRF have no native consistency screen. Compare to the exact
# working-scale floor, including equality. General size/neighborhood/Pareto
# options delegate to the same native selector used in the original MR run.
mr_exp_native_learner_selector <- function(fit, admission, settings, neighborhood) {
  rule <- settings$reselection
  if (!is.null(admission$consistency) || identical(rule, "maxcons"))
    stop("The captured selection rule requires a consistency screen outside learned-identifier MR.")
  # Send only the inputs used by the selector, including for historical fits
  # with large membership or influence matrices.
  if (identical(rule, "maxeff")) {
    selector <- function(beta) {
      # Native which.max picks the first maximum. With a common floor the
      # maximum passes exactly when at least one candidate passes.
      h <- max.col(t(beta), ties.method="first")
      if (!is.null(floor)) h[beta[cbind(h, seq_along(h))] < floor] <- NA_integer_
      h
    }
    environment(selector) <- list2env(list(floor=admission$effect_floor), parent=baseenv())
    return(selector)
  }
  selector <- function(beta) {
    vapply(seq_len(ncol(beta)), function(k) {
      value <- beta[, k]
      pass <- if (is.null(floor)) seq_along(value) else which(value >= floor)
      select(value, NULL, sizes, pass, rule, neighborhood, selection_rule, log_scale)
    }, integer(1))
  }
  environment(selector) <- list2env(list(floor=admission$effect_floor, sizes=fit$sizes,
    log_scale=fit$log_scale, rule=rule, selection_rule=settings$selection_rule,
    neighborhood=neighborhood, select=getFromNamespace(".fs_mr_select", "forestsearch")),
    parent=baseenv())
  selector
}

mr_exp_native_calibration <- function(df, candidates, spec, selected_members, admission,
                                      mr, star, inner, observed_bank=NULL,
                                      effect_neighborhood=.10, include_complement=TRUE,
                                      keep_winners=FALSE, assembled=NULL, subject_id=rownames(df),
                                      strict_bank=FALSE, mr_inference_args=list(), clinical_fit=NULL,
                                      parallel_args=NULL, selector=NULL) {
  conditioning <- "Native MR conditional on the realized learner candidate family"
  out <- list(intervals=mr_exp_native_calibration_rows(mr, NA_character_, ncol(star),
                                                       include_complement),
              conditioning=conditioning)
  defer <- function(reason) {
    pending <- is.na(out$intervals$reason)
    out$intervals$reason[pending] <- reason
    out
  }
  if (is.null(mr$debiased)) return(defer("The native analysis returned no fitted MR estimate."))
  if (!identical(mr$settings$multiplier, "gaussian"))
    return(defer("Both calibrated methods require a Gaussian native MR bank and Gaussian replay banks."))
  ids <- as.character(subject_id)
  stopifnot(length(ids) == nrow(df), !anyNA(ids), !anyDuplicated(ids), all(nzchar(ids)))
  for (bank in list(star, inner, observed_bank)) {
    if (!is.null(rownames(bank)) && !identical(rownames(bank), ids))
      stop("Named multiplier-bank rows must match the native analysis subject order.")
  }
  star <- mr_exp_mr_calibration_validate_bank(star, "star", length(ids), 20L)
  inner <- mr_exp_mr_calibration_validate_bank(inner, "inner", length(ids), 2L)
  fit <- clinical_fit
  if (is.null(fit))
    fit <- mr_exp_native_calibration_fit(df, candidates, selected_members, spec, assembled,
                                         ids, include_complement)
  h <- mr$selected_index
  out$winner <- h
  out$fit <- fit
  if (is.na(h) || !identical(fit$labels[[h]], mr$selected_label) ||
      !setequal(fit$candidates[[h]], selected_members))
    return(defer("The captured family does not reproduce the native observed subgroup."))
  if (any(!is.finite(fit$beta_sub)) || any(!is.finite(fit$Psi[, seq_along(fit$labels), drop=FALSE])))
    return(defer("A native ranking coordinate lacks finite subject-level clinical contributions."))
  if (is.null(selector))
    selector <- mr_exp_native_learner_selector(fit, admission, mr$settings, effect_neighborhood)
  out$selector <- selector
  h0 <- selector(matrix(fit$beta_sub, ncol=1L))
  if (is.na(h0) || !setequal(fit$candidates[[h0]], selected_members))
    return(defer("Zero-perturbation native MR reselection does not recover the observed learner subgroup."))
  targets <- c("selected", "complement")
  refs <- list(selected=mr, complement=mr$complement)
  suffixes <- c(selected="sub", complement="comp")
  # The stored source can refer to a winner-only scale in another native mode.
  if (identical(mr$ij_residual, "two_term")) {
    for (target in targets) {
      source <- refs[[target]]$debiased$ij_source
      if (length(source) == 1L)
        out$intervals$observed_ij_source[out$intervals$target == target] <- source
    }
  }
  usable <- vapply(refs, function(ref) {
    n <- ref$debiased$ij_draws
    if (length(n) == 1L && is.numeric(n) && is.finite(n) && n >= 0 && n == floor(n))
      as.integer(n) else NA_integer_
  }, integer(1))
  # Older native fits can store the selected identities without the IJ count.
  # Native targets use only wins with a fitted selected and fixed coordinate.
  saved_wins <- mr$reselection$winner
  if (is.null(observed_bank) && anyNA(usable) && length(saved_wins) &&
      is.numeric(saved_wins) && is.null(dim(saved_wins)) &&
      length(mr$settings$draws) == 1L && isTRUE(length(saved_wins) == mr$settings$draws) &&
      all(is.na(saved_wins) | saved_wins %in% seq_along(fit$labels))) {
    for (target in targets[is.na(usable)]) {
      indices <- seq_along(fit$labels) + if (target == "complement") length(fit$labels) else 0L
      fitted <- is.finite(c(fit$beta_sub, fit$beta_comp)[indices]) &
                colSums(!is.finite(fit$Psi[, indices, drop=FALSE])) == 0L
      if (fitted[h]) usable[[target]] <- sum(fitted[saved_wins], na.rm=TRUE)
    }
  }
  out$intervals$observed_usable <- unname(usable[out$intervals$target])
  ij_scale <- vapply(refs, function(ref) mr_exp_native_two_term_se(mr, ref, mr_inference_args), numeric(1))
  recovered <- setNames(rep(NA_real_, length(targets)), targets)
  close <- function(a,b) {
    length(a)==1L && length(b)==1L && (isTRUE(all.equal(as.numeric(a), as.numeric(b),
                                                         tolerance=1e-8)) || is.na(a) && is.na(b))
  }
  if (!is.null(observed_bank)) {
    observed_bank <- mr_exp_mr_calibration_validate_bank(observed_bank, "observed_bank", length(ids), 2L)
    observed <- mr_exp_observed_replay_state(fit, selector, h0, observed_bank, keep_winners=TRUE)
    winners <- attr(observed, "inner_winners")[,1L]
    if (!is.null(mr$reselection$winner) &&
        !identical(as.integer(mr$reselection$winner), as.integer(winners)))
      return(defer("The observed-bank reselection identities differ from native MR."))
    if (!keep_winners) attr(observed, "inner_winners") <- NULL
    out$observed <- observed
    for (target in targets) {
      ref <- refs[[target]]
      if (is.null(ref$debiased)) next
      t <- suffixes[[target]]
      rows <- out$intervals$target == target
      center <- out$intervals$estimate[which(rows)[1]]
      replay_count <- as.integer(observed[[paste0("n_inner_",t)]])
      mr_matches <- close(center, observed[[paste0("mr_",t)]]) &&
          close(ref$selection_bias, observed[[paste0("bias_",t,"_selection")]]) &&
          close(ref$fixed_bias, observed[[paste0("bias_",t,"_fixed")]]) &&
          (is.na(usable[[target]]) || close(usable[[target]], replay_count))
      recorded_ij <- ij_scale[[target]]
      ij_mismatch <- length(recorded_ij)==1L && is.finite(recorded_ij) &&
          !close(recorded_ij, observed[[paste0("ij_",t,"_se")]])
      if (strict_bank && (!mr_matches || ij_mismatch))
        return(defer("The supplied or recovered bank does not reproduce the saved native MR/IJ results."))
      if (!mr_matches)
        out$intervals$reason[rows] <- "The observed-bank two-term MR or usable draws do not reproduce the native target."
      if (mr_matches && !ij_mismatch)
        out$intervals$observed_ij_source[rows] <- observed[[paste0("ij_",t,"_source")]]
      if (mr_matches && is.na(usable[[target]])) {
        usable[[target]] <- replay_count
        out$intervals$observed_usable[rows] <- replay_count
      }
      if (all(is.na(out$intervals$reason[rows])) && ij_mismatch)
        out$intervals$reason[rows & out$intervals$method=="calibrated_ij"] <-
          "The observed-bank two-term IJ scale does not reproduce the native target."
      # A saved historical fit may have retained only its alternate reported
      # scale. Recover the original two-term IJ from its verified native
      # subject bank and biases, with the package's finite-bank fallback.
      if (mr_matches && !is.finite(recorded_ij) && is.finite(center)) {
        G <- length(fit$beta_sub)
        offset <- if (target == "selected") 0L else G
        increments <- crossprod(fit$Psi[, offset+seq_len(G), drop=FALSE], observed_bank)
        chosen <- increments[cbind(winners, seq_along(winners))]
        fixed <- increments[h,]
        ok <- which(is.finite(chosen) & is.finite(fixed))
        ordinary_se <- if (target == "selected") fit$se_sub[h] else fit$se_comp[h]
        residual <- (ref$selection_bias + ref$fixed_bias) - chosen - fixed
        native_ij <- getFromNamespace(".fs_mr_ij_var","forestsearch")(observed_bank, residual, ok)
        resolved <- getFromNamespace(".fs_mr_se_from_ij","forestsearch")(native_ij, ordinary_se)
        recovered[[target]] <- resolved$se
        ij_scale[[target]] <- resolved$se
      }
    }
  }
  out$recovered_ij_scale <- recovered
  out$ij_scale_source <- ifelse(is.finite(recovered), "verified native-bank two-term residual",
                                ifelse(is.finite(ij_scale), "stored native scale", NA_character_))
  if (!any(is.na(out$intervals$reason))) return(out)
  states <- mr_exp_calibration_bank(fit, star, inner, select=selector, keep_winners=keep_winners,
                                    parallel_args=parallel_args)
  out$states <- states
  ordinary <- mr_exp_ordinary_roots(fit, states)
  norms <- sqrt(colSums(fit$Psi^2))
  parent_counts <- list()
  for (i in which(is.na(out$intervals$reason))) {
    target <- out$intervals$target[i]
    ref <- refs[[target]]
    ij <- out$intervals$method[i] == "calibrated_ij"
    index <- h + if (target == "complement") length(fit$beta_sub) else 0L
    scale <- if (ij) ij_scale[[target]] else norms[index]
    root <- if (ij) states[[paste0("T_", suffixes[[target]])]] else ordinary[[target]]
    count <- sum(is.finite(root))
    center <- out$intervals$estimate[i]
    out$intervals$usable_roots[i] <- count
    suffix <- suffixes[[target]]
    n_inner <- states[[paste0("n_inner_", suffix)]]
    status <- rep("finite root", length(root))
    missing <- !is.finite(root)
    status[missing] <- "nonfinite numerator or studentizer"
    status[which(missing & n_inner < 2L)] <- "fewer than two usable inner draws"
    target_center <- if (target == "selected") fit$beta_sub else fit$beta_comp
    status[missing & !is.finite(target_center[states$selected_index])] <- "unavailable parent target"
    status[missing & is.na(states$selected_index)] <- "no parent selection"
    source <- states[[paste0("ij_", suffix, "_source")]]
    source[is.na(source)] <- "unavailable"
    tab <- as.data.frame(table(root_status=status, parent_ij_source=source), stringsAsFactors=FALSE)
    parent_counts[[i]] <- data.frame(target, method=out$intervals$method[i],
                                      tab[tab$Freq > 0L, , drop=FALSE])
    out$intervals$reason[i] <- if (is.null(ref$debiased)) {
      "The native clinical fit for this reporting target is unavailable."
    } else if (target == "complement" && is.na(usable[[target]])) {
      "The observed complement MR usable count cannot be established."
    } else if (target == "complement" && usable[[target]] == 0L) {
      "The observed complement has zero usable native MR draws."
    } else if (!is.finite(center)) {
      "The native two-term MR estimate for this target is unavailable."
    } else if (length(scale) != 1L || !is.finite(scale) || scale <= 0) {
      if (ij) "The native fit lacks an identifiable positive observed two-term IJ scale for this target." else
        "The observed clinical influence norm is missing or nonpositive."
    } else if (!count) {
      "No finite studentized roots for this target in the outer calibration bank."
    } else {
      probs <- c(.95,.05,.975,.025)
      quantiles <- vapply(probs, function(p) mr_exp_mr_calibration_quantile(root,p), numeric(1))
      limits <- center - scale*quantiles
      out$intervals[i,c("lower_95","upper_95","lower_95_two_sided","upper_95_two_sided")] <- as.list(limits)
      out$intervals$available[i] <- all(is.finite(limits))
      if (out$intervals$available[i]) NA_character_ else "Nonfinite endpoint after calibration on the working scale."
    }
  }
  out$parent_counts <- do.call(rbind, parent_counts)
  out
}
