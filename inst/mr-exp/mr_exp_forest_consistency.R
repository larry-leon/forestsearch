# Recompute the native rounded-Pcons admission floor and verify it against the
# actual fs_mr_inference frame before passing it to the maxeffCons selector.
mr_exp_forest_floors <- function(clinical, admission, digits) {
  if (length(admission$effect_floor) != 1L || length(admission$consistency$c_cons) != 1L ||
      length(admission$consistency$p_star) != 1L || length(digits) != 1L)
    stop("Forest maxeffCons calibration requires the native effect floor, consistency cutoff and Pcons rounding.")
  effective <- getFromNamespace(".fs_pcons_eff", "forestsearch")(admission$consistency$p_star, digits)
  pmax(admission$effect_floor, admission$consistency$c_cons +
         stats::qnorm((1 + effective) / 2) * clinical$se_sub)
}

mr_exp_forest_selector <- function(clinical, admission, digits) {
  # The worker resolves its own registered package routine. Only the ordered
  # floor vector travels with this closure, even for a large candidate family.
  selector <- function(beta) {
    if (is.integer(beta)) storage.mode(beta) <- "double"
    .Call(C_mr_exp_forest_winners, beta, floors)
  }
  environment(selector) <- list2env(
    list(floors = mr_exp_forest_floors(clinical, admission, digits)),
    parent = asNamespace("forestsearch"))
  selector
}

mr_exp_forest_clinical <- function(context, subject_id) {
  subgroup <- context$asm
  members <- context$candidates[subgroup$keep]
  n <- nrow(context$df)
  groups <- length(members)
  ids <- as.character(subject_id)
  if (!identical(as.character(context$df$id), ids) || length(ids) != n ||
      anyNA(ids) || anyDuplicated(ids) || any(!nzchar(ids)))
    stop("Forest MR subject IDs must match the unique ordered analysis subjects.")
  if (groups == 0L || length(subgroup$keep) != length(context$candidates) ||
      !identical(subgroup$names, names(members)) || !identical(dim(subgroup$B), c(n, groups)) ||
      length(subgroup$beta_hat) != groups || length(subgroup$sigma_D) != groups ||
      length(context$sel) != 1L || !(context$sel %in% seq_len(groups)) ||
      !setequal(context$selected_members, members[[context$sel]]))
    stop("The captured forest MR family does not reproduce the native selected identity.")
  if (!all(is.finite(subgroup$B)) || !all(is.finite(subgroup$beta_hat)) ||
      !all(is.finite(subgroup$sigma_D) & subgroup$sigma_D > 0))
    stop("Forest maxeffCons requires finite clinical coordinates, influences and positive subgroup scales.")

  complements <- lapply(members, function(index) setdiff(seq_len(n), index))
  if (isTRUE(context$include_complement)) {
    # Observed winners retain exactly their native complement fits (including
    # failures). Only previously unattempted columns need clinical fits.
    influences <- context$Bc
    estimates <- context$bh_c
    scales <- context$sdv_c
    if (!identical(dim(influences), c(n, groups)) || length(estimates) != groups ||
        length(scales) != groups || !(context$sel %in% context$winset))
      stop("The native forest MR complement columns or observed winner indices are incomplete.")
    pending <- setdiff(seq_len(groups), context$winset)
    if (length(pending)) {
      fitted <- getFromNamespace(".fs_mr_assemble", "forestsearch")(
        context$df, complements[pending], context$spec)
      index <- pending[fitted$keep]
      influences[, index] <- fitted$B
      estimates[index] <- fitted$beta_hat
      scales[index] <- fitted$sigma_D
    }
    unavailable <- !is.finite(estimates) | !is.finite(scales) | colSums(!is.finite(influences)) > 0L
    influences[, unavailable] <- NA_real_
    estimates[unavailable] <- scales[unavailable] <- NA_real_
  } else {
    influences <- matrix(NA_real_, n, groups)
    estimates <- scales <- rep(NA_real_, groups)
  }
  psi <- cbind(subgroup$B, influences)
  dimnames(psi) <- list(ids, c(subgroup$names, paste0(subgroup$names, "^c")))
  clinical <- list(candidates = members, complement_members = complements, labels = subgroup$names,
                   sizes = subgroup$sizes, beta_sub = subgroup$beta_hat, beta_comp = estimates,
                   se_sub = subgroup$sigma_D, se_comp = scales, log_scale = subgroup$log_scale,
                   Psi = psi, subject_id = ids)
  if (!identical(as.numeric(context$t_g), mr_exp_forest_floors(clinical, context$admission, context$digits)))
    stop("The forest replay admission floors differ from those used for native MR.")
  clinical
}
