# Source from the repository root after pkgload::load_all(".").  A normal
# saved-fit analysis continues to use its original observed MR result.  This
# opt-in helper freezes the clinical coordinates and explicitly refreshes it.
if (!exists("mr_exp_forestsearch_ci", mode = "function"))
  source("development_experimental/mr_exp_forestsearch_ci.R", local = TRUE)

mr_exp_precision_prepare <- function(saved_fit) {
  engine <- environment(mr_exp_forestsearch_ci)
  wrapped <- !inherits(saved_fit, "forestsearch") && inherits(saved_fit$analysis, "forestsearch")
  original <- if (wrapped) saved_fit$analysis else saved_fit
  ref <- engine$mr_exp_native_from_fit(original, context_only = TRUE)
  context <- ref$context
  if (is.null(context)) {
    reason <- c(ref$native_mr_reason, ref$replay_reason)
    stop(if (length(reason)) paste(reason, collapse = " ") else
      "An existing Gaussian native DINA or GRF MR fit is required for a bank refresh.", call. = FALSE)
  }
  include <- !identical(context$mr_inference_args$include_complement, FALSE)
  family <- context$candidates
  if (!any(vapply(family, setequal, logical(1), context$selected_members)))
    family[[".selected_H"]] <- context$selected_members

  clinical <- if (wrapped) saved_fit$calibration$fit
  if (is.null(clinical)) {
    # A bare forestsearch fit stores its learner inputs and results but can
    # omit the influence matrix. Assemble the saved clinical models once.
    clinical <- engine$mr_exp_native_calibration_fit(
      context$df, family, context$selected_members, context$spec,
      assembled = NULL, subject_id = ref$subject_id, include_complement = include)
  }
  ids <- ref$subject_id
  h <- original$mr_inference$selected_index
  g <- seq_along(clinical$labels)
  keep <- names(family) %in% clinical$labels
  stopifnot(length(g) > 0L, length(h) == 1L, h %in% g,
            identical(family[keep], clinical$candidates),
            identical(names(family)[keep], clinical$labels),
            identical(clinical$subject_id, ids),
            identical(dimnames(clinical$Psi), list(ids, c(clinical$labels, paste0(clinical$labels, "^c")))),
            identical(unname(clinical$complement_members),
                      unname(lapply(family[keep], function(m) setdiff(seq_along(ids), m)))),
            setequal(clinical$candidates[[h]], context$selected_members))
  assembled <- list(B = unname(clinical$Psi[, g, drop = FALSE]),
                    beta_hat = clinical$beta_sub, sigma_D = clinical$se_sub,
                    sizes = clinical$sizes, names = clinical$labels,
                    keep = keep, log_scale = clinical$log_scale)
  # Native complement fitting requests subsets of df by rows, in this order.
  # Preserve duplicate candidate columns in the ledger, including those with
  # identical memberships. They have identical clinical fits on those rows.
  rows <- rownames(as.data.frame(context$df))
  ordinary <- ref$intervals[ref$intervals$method == "Naive unadjusted", , drop = FALSE]
  structure(list(original_fit = original, clinical = clinical, context = context,
                 family = family, assembled = assembled, include_complement = include,
                 complement_rows = lapply(clinical$complement_members, function(m) rows[m]),
                 members = ref$members, subject_id = ids, ordinary = ordinary),
            class = "mr_exp_precision_fixed")
}

mr_exp_precision_chain <- function(fixed, observed, star, inner, keep_winners = FALSE,
                                   streams = NULL) {
  stopifnot(inherits(fixed, "mr_exp_precision_fixed"), is.logical(keep_winners),
            length(keep_winners) == 1L, !is.na(keep_winners))
  engine <- environment(mr_exp_forestsearch_ci)
  ids <- fixed$subject_id
  check_bank <- function(x, label, minimum) {
    bank <- engine$mr_exp_mr_calibration_validate_bank(x, label, length(ids), minimum)
    if (!is.null(rownames(bank)) && !identical(rownames(bank), ids))
      stop(label, " row names differ from the frozen native subject order.", call. = FALSE)
    bank
  }
  observed <- check_bank(observed, "observed", 2L)
  star <- check_bank(star, "outer", 20L)
  inner <- check_bank(inner, "inner", 2L)

  # Keep the package's actual observed estimator, denominator handling, IJ,
  # fallback and auxiliary outputs. Only its data-dependent clinical inputs
  # and Gaussian bank generator are locally rebound. No namespace is changed.
  ns <- asNamespace("forestsearch")
  ns$.fs_preserve_rng()
  # The optional native field draws auxiliary Gaussian arrays. Starting the
  # native routine in the recorded observed stream also fixes its RNG kind.
  # The three explicit matrices alone determine both new calibrated methods.
  field <- identical(fixed$context$mr_inference_args$ci_method, "field")
  if (field && !is.null(streams)) {
    stream <- streams$observed
    if (!is.integer(stream) || length(stream) != 7L || is.na(stream[1L]) ||
        stream[1L] %% 100L != 7L)
      stop("A native field refresh needs its observed L'Ecuyer-CMRG stream.", call. = FALSE)
    assign(".Random.seed", stream, envir = .GlobalEnv)
  }
  scope <- new.env(parent = ns)
  local_native <- function(name) {
    f <- get(name, ns, inherits = FALSE)
    environment(f) <- scope
    f
  }
  apply_mr <- local_native(".fs_apply_mr")
  scope$fs_mr_inference <- local_native("fs_mr_inference")
  scope$.fs_mr_field_complement <- local_native(".fs_mr_field_complement")
  scope$.fs_mr_assemble <- function(df, candidates, spec) {
    stopifnot(identical(candidates, fixed$family), identical(spec, fixed$context$spec))
    fixed$assembled
  }
  clinical <- fixed$clinical
  scope$.fs_mr_pieces <- function(df_sub, spec) {
    stopifnot(identical(spec, fixed$context$spec))
    j <- match(TRUE, vapply(fixed$complement_rows, identical, logical(1L), rownames(df_sub)))
    if (is.na(j))
      stop("Native MR requested an unknown clinical membership.", call. = FALSE)
    if (!is.finite(clinical$beta_comp[j])) return(NULL)
    m <- clinical$complement_members[[j]]
    list(beta_hat = clinical$beta_comp[j], sigma_D = clinical$se_comp[j],
         dfbeta = clinical$Psi[m, length(clinical$labels) + j], log_scale = clinical$log_scale)
  }
  scope$.fs_mr_multipliers <- function(n, draws, type) {
    stopifnot(identical(type, "gaussian"), n == nrow(observed), draws == ncol(observed))
    # A native field fit without its own recorded seed starts its auxiliary
    # field RNG immediately after the native observed bank. Match the existing
    # explicit-bank adapter in this case; the two calibrated CIs use only the
    # supplied matrices. With a seed the native field resets its own stream.
    if (identical(context$mr_inference_args$ci_method, "field") &&
        is.null(context$mr_inference_args$seed) && is.null(context$seedit))
      invisible(ns$.fs_mr_multipliers(n, draws, type))
    observed
  }

  context <- fixed$context
  context$mr_inference_args$draws <- ncol(observed)
  context$mr_inference_args$multiplier <- "gaussian"
  mr <- do.call(apply_mr, context)
  if (is.null(mr$debiased))
    stop("Native MR refresh failed on the frozen clinical fit.", call. = FALSE)
  previous <- fixed$original_fit[["mr_inference"]]
  controls <- setdiff(names(previous$settings), "draws")
  stopifnot(identical(mr$selected_label, previous$selected_label),
            identical(mr$settings[controls], previous$settings[controls]))
  analysis <- fixed$original_fit
  analysis$mr_inference <- mr
  analysis$mr_harm_confirmed <- isTRUE(mr$harm_flag)
  analysis$args_call_all$mr_inference_args <- context$mr_inference_args
  analysis$mr_precision_explicit_bank <- TRUE
  native <- engine$mr_exp_native_intervals(analysis, context$spec, fixed$members,
                                          native_reason = NULL, fixed_ordinary = fixed$ordinary)
  inputs <- context[c("df", "candidates", "spec", "selected_members", "admission",
                      "effect_neighborhood", "mr_inference_args")]
  calibrated <- do.call(engine$mr_exp_native_calibration, c(inputs, list(
    mr = mr, star = star, inner = inner, observed_bank = observed, strict_bank = FALSE,
    include_complement = fixed$include_complement, keep_winners = keep_winners,
    subject_id = ids, clinical_fit = clinical)))
  calibrated$bank_sizes <- c(observed = ncol(observed), outer = ncol(star), inner = ncol(inner))
  calibrated$bank_origins <- c(observed = "supplied", outer = "supplied", inner = "supplied")
  if (field)
    calibrated$native_field_stream <- list(start = streams$observed,
      origin = if (is.null(streams)) "caller RNG" else "observed stream",
      native_seed = context$mr_inference_args$seed, seedit = context$seedit)
  list(analysis = analysis, members = fixed$members, subject_id = ids,
       intervals = engine$combine_intervals(native, calibrated$intervals),
       native_mr_added = FALSE, native_mr_refreshed = TRUE, native_mr_reason = NULL,
       calibration = calibrated,
       conditioning = "Native MR conditional on the learner's realized candidate family")
}
