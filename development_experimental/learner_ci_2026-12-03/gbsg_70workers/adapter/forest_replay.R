# GBSG maxeffCons preparation from the fresh native Section 9B call.
# Retain the v02 admission formula, ordered rows and complement preparation.
forest_mr_floors <- function(clinical, admission, digits) {
  stopifnot(length(admission$effect_floor) == 1L,
            length(admission$consistency$c_cons) == 1L,
            length(admission$consistency$p_star) == 1L, length(digits) == 1L)
  effective <- getFromNamespace(".fs_pcons_eff", "forestsearch")(admission$consistency$p_star, digits)
  pmax(admission$effect_floor, admission$consistency$c_cons +
         stats::qnorm((1 + effective) / 2) * clinical$se_sub)
}

forest_mr_prepare <- function(capture) {
  fit <- capture$analysis
  x <- capture$native_mr_inputs
  if (!length(x$selected_members))
    stop("The native forest analysis selected no subgroup; no selected-target MR calibration.")
  cfg <- fit$args_call_all
  mr <- fit$mr_inference
  stopifnot(identical(cfg$subgroup_method, "consistency"),
            identical(cfg$sg_focus, "maxeffCons"),
            identical(x$spec$outcome_type, "survival"), identical(x$spec$effect_measure, "HR"),
            identical(x$multiplier, "gaussian"), identical(x$reselection, "maxeff"),
            identical(mr$ij_residual, "two_term"), identical(mr$ci_method, "ij"),
            identical(x$admission, fit$admission), isTRUE(x$include_complement),
            identical(cfg$consistency_method, "resample"),
            identical(x$sel, mr$selected_index))
  a <- x$asm
  m <- x$candidates[a$keep]
  n <- nrow(x$df)
  g <- length(m)
  ids <- as.character(x$df$id)
  stopifnot(identical(names(m), a$names), identical(dim(a$B), c(n, g)),
            all(is.finite(a$B)), all(is.finite(a$beta_hat)),
            all(is.finite(a$sigma_D) & a$sigma_D > 0),
            setequal(x$selected_members, m[[x$sel]]),
            identical(as.character(cfg$df.analysis[[cfg$id.name]]), ids), !anyDuplicated(ids))
  comp <- lapply(m, function(s) setdiff(seq_len(n), s))
  # Reuse every complement the original MR actually fitted, including its
  # failed fits. Complete the remaining columns with its own native assembler.
  bc <- x$Bc
  bh <- x$bh_c
  sd <- x$sdv_c
  stopifnot(identical(dim(bc), c(n, g)), length(bh) == g, length(sd) == g)
  rest <- setdiff(seq_len(g), x$winset)
  if (length(rest)) {
    added <- getFromNamespace(".fs_mr_assemble", "forestsearch")(x$df, comp[rest], x$spec)
    j <- rest[added$keep]
    bc[, j] <- added$B
    bh[j] <- added$beta_hat
    sd[j] <- added$sigma_D
  }
  unavailable <- !is.finite(bh) | !is.finite(sd) | colSums(!is.finite(bc)) > 0L
  bc[, unavailable] <- NA_real_
  bh[unavailable] <- sd[unavailable] <- NA_real_
  psi <- cbind(a$B, bc)
  dimnames(psi) <- list(ids, c(a$names, paste0(a$names, "^c")))
  clinical <- list(candidates = m, complement_members = comp, labels = a$names,
                   sizes = a$sizes, beta_sub = a$beta_hat, beta_comp = bh,
                   se_sub = a$sigma_D, se_comp = sd, log_scale = a$log_scale,
                   Psi = psi, subject_id = ids)
  stopifnot(identical(as.numeric(x$t_g), forest_mr_floors(clinical, x$admission, x$digits)))
  select <- environment(forest_mr_fixed_ci)$selector(clinical, x$admission, x$digits)
  if (!identical(select(matrix(a$beta_hat, ncol = 1L)), x$sel))
    stop("The zero-perturbation native MR winner differs from the observed forest identity.")
  context <- list(df = x$df, candidates = x$candidates, selected_members = x$selected_members,
                  spec = x$spec, admission = x$admission, digits = x$digits,
                  effect_neighborhood = cfg$effect_neighborhood, mr_inference_args = cfg$mr_inference_args)
  engine <- environment(forestsearch::mr_exp_forestsearch_ci)
  members <- list(selected = m[[x$sel]], complement = comp[[x$sel]])
  native <- engine$mr_exp_native_intervals(fit, x$spec, members, native_reason = NULL)
  structure(list(original_fit = fit, clinical = clinical, context = context,
                 members = members, subject_id = ids,
                 ordinary = native[native$method == "Naive unadjusted", ]),
            class = "gbsg_forest_fixed")
}
