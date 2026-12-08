mr_exp_forestsearch_ci <- local({
  modules <- c("mr_exp_mr_calibration", "mr_exp_blocked_calibration",
               "mr_exp_forest_identifier", "mr_exp_native_reference",
               "mr_exp_native_calibration", "mr_exp_forest_consistency")
  # Populate the private engine once, while building/loading the package.
  # The serialized closure retains these bindings alongside its numerical callers.
  module_dir <- mr_exp_resource_dir()
  for (module in modules)
    sys.source(file.path(module_dir, paste0(module, ".R")), envir = environment(), keep.source = FALSE)
  rm(module_dir, module, modules)

  check_names <- function(x, label) {
    if (!is.list(x) || (length(x) && (is.null(names(x)) || anyNA(names(x)) ||
                                      any(!nzchar(names(x))) || anyDuplicated(names(x))))) {
      stop(label, " must contain uniquely named arguments", call. = FALSE)
    }
  }

  bank_size <- function(requested, supplied, default, minimum, label) {
    if (!is.null(supplied) && !is.matrix(supplied))
      stop(label, " bank must be a subject-by-draw matrix", call. = FALSE)
    if (is.null(requested)) requested <- if (is.null(supplied)) default else ncol(supplied)
    if (!is.numeric(requested) || length(requested) != 1L || !is.finite(requested) ||
        requested < minimum || requested > .Machine$integer.max || requested != floor(requested))
      stop(label, " draw count must be an integer >= ", minimum, call. = FALSE)
    if (!is.null(supplied) && requested != ncol(supplied))
      stop(label, " draw count differs from the supplied number of columns", call. = FALSE)
    as.integer(requested)
  }

  # Use separate substreams for each layer even if the caller supplies one bank.
  # Returning restores the caller's RNG state, including when no seed existed.
  make_banks <- function(id, controls, outer_size, inner_size, seed) {
    getFromNamespace(".fs_preserve_rng", "forestsearch")()
    RNGkind("L'Ecuyer-CMRG")
    set.seed(seed)
    outer_seed <- parallel::nextRNGSubStream(.Random.seed)
    inner_seed <- parallel::nextRNGSubStream(outer_seed)
    bank <- function(x, size, stream, label) {
      if (is.null(x)) {
        assign(".Random.seed", stream, envir = .GlobalEnv)
        return(matrix(stats::rnorm(length(id) * as.double(size)), nrow = length(id),
                      dimnames = list(id, NULL)))
      }
      x <- mr_exp_mr_calibration_validate_bank(x, label, length(id), size)
      if (!is.null(rownames(x)) && !identical(rownames(x), id))
        stop(label, " row names differ from the native analysis subject order", call. = FALSE)
      x
    }
    list(star = bank(controls$star, outer_size, outer_seed, "outer bank"),
         inner = bank(controls[["inner"]], inner_size, inner_seed, "inner bank"))
  }

  # All displayed estimates and limits are on the working coefficient scale.
  # A method can supply a two-sided interval without reporting one-sided bounds.
  combine_intervals <- function(native, calibrated) {
    calibrated$source <- "calibration"
    cols <- union(names(native), names(calibrated))
    fill <- function(x) {
      for (col in setdiff(cols, names(x))) x[[col]] <- rep(NA, nrow(x))
      x[, cols, drop = FALSE]
    }
    out <- rbind(fill(native), fill(calibrated))
    out$available <- is.finite(out$lower_95_two_sided) & is.finite(out$upper_95_two_sided)
    rownames(out) <- NULL
    out
  }

  analyze <- function(df.analysis, ..., mr_inference_args = list(), calibration = list(),
                      parallel_args = NULL) {
    args <- list(...)
    check_names(args, "forestsearch options")
    if (is.null(mr_inference_args)) mr_inference_args <- list()
    if (is.null(calibration)) calibration <- list()
    check_names(mr_inference_args, "mr_inference_args")
    check_names(calibration, "calibration")
    if (!is.null(parallel_args)) check_names(parallel_args, "parallel_args")
    allowed <- c("outer_draws", "inner_draws", "seed", "observed_bank", "star", "inner",
                 "keep_winners")
    unknown <- setdiff(names(calibration), allowed)
    if (length(unknown)) stop("Unknown calibration control: ", paste(unknown, collapse = ", "))
    saved_fit <- inherits(df.analysis, "forestsearch")
    method <- if (saved_fit) df.analysis[["subgroup_method"]] else args$subgroup_method
    if (saved_fit && is.null(method)) method <- df.analysis$args_call_all$subgroup_method
    forest <- identical(method, "consistency")
    if (forest && saved_fit)
      stop("Forest maxeffCons calibration requires new data. A saved forest fit omits the native MR preparation.",
           call. = FALSE)
    if (forest && !identical(args$sg_focus, "maxeffCons"))
      stop("Forest calibration supports subgroup_method='consistency' with sg_focus='maxeffCons'.",
           call. = FALSE)
    if (!isTRUE(method %in% c("dina", "grf", "consistency")))
      stop("Choose subgroup_method='dina', 'grf', or 'consistency' with sg_focus='maxeffCons'.", call. = FALSE)
    add_mr <- length(mr_inference_args) > 0L
    if (saved_fit && (length(args) || (add_mr && !is.null(df.analysis[["mr_inference"]]))))
      stop("A saved forestsearch fit fixes its native options. Supply calibration controls only.",
           call. = FALSE)
    if (!saved_fit || add_mr) {
      if (is.null(mr_inference_args$multiplier)) mr_inference_args$multiplier <- "gaussian"
      if (is.null(mr_inference_args$include_complement)) mr_inference_args$include_complement <- TRUE
      if (!is.null(calibration$observed_bank)) {
        mr_inference_args$draws <- bank_size(mr_inference_args$draws, calibration$observed_bank,
                                             NULL, 2L, "Observed")
      }
    }
    if (saved_fit) {
      ref <- mr_exp_native_from_fit(df.analysis, observed_bank = calibration$observed_bank,
                                    mr_inference_args = if (add_mr) mr_inference_args)
    } else {
      if (!is.null(parallel_args)) args$parallel_args <- parallel_args
      if (is.null(args$mr_inference)) args$mr_inference <- TRUE
      args$df.analysis <- df.analysis
      args$mr_inference_args <- mr_inference_args
      ref <- mr_exp_native_reference(args, observed_bank = calibration$observed_bank)
    }
    include_comp <- !identical(ref$analysis$args_call_all$mr_inference_args$include_complement, FALSE)
    mr <- ref$analysis[["mr_inference"]]
    conditioning <- if (forest)
      "Native forest Section 9B MR family with per-draw effect and consistency admission." else
      "Native MR conditional on the learner's realized candidate family"
    unavailable <- function(reason, outer_draws = NA_integer_) {
      list(intervals = mr_exp_native_calibration_rows(mr, reason, outer_draws, include_comp),
           conditioning = conditioning)
    }

    reason <- ref$native_mr_reason
    if (is.null(reason) && is.null(mr$debiased))
      reason <- "The native analysis returned no MR estimate for the observed selection"
    if (is.null(reason)) reason <- ref$replay_reason
    if (is.null(reason) && !identical(mr$settings$multiplier, "gaussian"))
      reason <- paste0("Native MR used ", mr$settings$multiplier,
                       " multipliers. Both calibrated methods require a Gaussian observed bank.")
    if (forest && is.null(reason)) {
      config <- ref$analysis$args_call_all
      reason <- if (!identical(ref$spec$outcome_type, "survival") || !identical(ref$spec$effect_measure, "HR"))
        "Forest maxeffCons calibration currently supports Cox hazard ratios." else
        if (!identical(config$consistency_method, "resample") || !identical(mr$settings$reselection, "maxeff"))
          "Forest maxeffCons calibration requires native resample consistency and maximal-effect reselection." else
        if (!identical(mr$ci_method, "ij") || !identical(mr$ij_residual, "two_term"))
          "Forest maxeffCons calibration requires ci_method='ij' and ij_residual='two_term'." else
        if (!include_comp) "Forest maxeffCons calibration requires include_complement=TRUE." else
        if (is.null(ref$context$asm)) "The native forest MR preparation was unavailable for calibration."
    }
    if (!is.null(reason)) {
      result <- unavailable(reason)
    } else {
      # New-method failures leave the complete native fit and its intervals available.
      outer_size <- NA_integer_
      result <- tryCatch({
        outer_size <- bank_size(calibration$outer_draws, calibration$star, 500L, 20L, "Outer")
        inner_size <- bank_size(calibration$inner_draws, calibration[["inner"]], 500L, 2L, "Inner")
        seed <- calibration$seed
        if (is.null(seed)) seed <- 1L
        if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
            abs(seed) > .Machine$integer.max || seed != floor(seed))
          stop("Calibration seed must be a finite integer")
        keep <- calibration$keep_winners
        if (is.null(keep)) keep <- FALSE
        if (!is.logical(keep) || length(keep) != 1L || is.na(keep))
          stop("keep_winners must be TRUE or FALSE")
        banks <- make_banks(ref$subject_id, calibration, outer_size, inner_size, seed)
        # PSOCK nodes retain the startup call stack. Refer to banks and fits
        # by name so the cluster fingerprint does not serialize them per node.
        x <- ref$context
        clinical <- selector <- NULL
        if (forest) {
          clinical <- mr_exp_forest_clinical(x, ref$subject_id)
          selector <- mr_exp_forest_selector(clinical, x$admission, x$digits)
          if (!identical(selector(matrix(clinical$beta_sub, ncol = 1L)), mr$selected_index))
            stop("Zero-perturbation forest reselection differs from the native selected index.")
        }
        calibrated <- mr_exp_native_calibration(
          df = x$df, candidates = x$candidates, spec = x$spec,
          selected_members = x$selected_members, admission = x$admission,
          effect_neighborhood = x$effect_neighborhood, mr_inference_args = x$mr_inference_args,
          mr = mr, star = banks$star, inner = banks$inner, observed_bank = ref$observed_bank,
          assembled = ref$assembled, subject_id = ref$subject_id, include_complement = include_comp,
          keep_winners = keep, strict_bank = saved_fit, parallel_args = parallel_args,
          clinical_fit = clinical, selector = selector)
        if (forest) calibrated$conditioning <- conditioning
        calibrated$bank_sizes <- c(observed = mr$settings$draws,
                                   outer = ncol(banks$star), inner = ncol(banks$inner))
        calibrated$seed <- seed
        recorded <- ref$analysis$args_call_all
        observed_seed <- recorded$mr_inference_args$seed
        if (is.null(observed_seed)) observed_seed <- recorded$seedit
        calibrated$bank_seeds <- c(
          observed = if (is.null(calibration$observed_bank) && length(observed_seed)) observed_seed else NA_integer_,
          outer = if (is.null(calibration$star)) seed else NA_integer_,
          inner = if (is.null(calibration[["inner"]])) seed else NA_integer_)
        # The outer and inner banks use successive L'Ecuyer substreams of seed.
        # Explicit matrices need no RNG; their generating seeds may be unknown.
        calibrated$bank_origins <- c(observed = if (!is.null(calibration$observed_bank)) "supplied" else
          if (saved_fit && !add_mr) "regenerated from saved native seed" else "native",
          outer = if (is.null(calibration$star)) "first calibration substream" else "supplied",
          inner = if (is.null(calibration[["inner"]])) "second calibration substream" else "supplied")
        calibrated
      }, error = function(e) unavailable(conditionMessage(e), outer_size))
    }
    # Older fits can lack the stored two-term scale. Only a verified replay
    # can supply these missing bounds. Existing native limits stay primary.
    native <- ref$intervals
    recovered <- result$recovered_ij_scale
    endpoints <- c("lower_95", "upper_95", "lower_95_two_sided", "upper_95_two_sided")
    for (target in names(recovered)[is.finite(recovered)]) {
      i <- which(native$target == target & native$method == "Original normal MR-IJ")
      if (length(i) != 1L) next
      missing <- !is.finite(unlist(native[i, endpoints], use.names = FALSE))
      if (any(missing)) {
        z <- stats::qnorm(c(.05, .95, .025, .975))
        limits <- native$estimate[i] + z * recovered[[target]]
        native[i, endpoints[missing]] <- as.list(limits[missing])
        native$source[i] <- "native reconstruction"
        if (all(is.finite(limits))) native$reason[i] <- NA_character_
      }
    }
    list(analysis = ref$analysis, members = ref$members, subject_id = ref$subject_id,
         intervals = combine_intervals(native, result$intervals),
         native_mr_added = isTRUE(ref$native_mr_added), native_mr_reason = ref$native_mr_reason, calibration = result, conditioning = conditioning)
  }

  function(df.analysis, ..., mr_inference_args = list(), calibration = list(), parallel_args = NULL) {
    result <- analyze(df.analysis, ..., mr_inference_args = mr_inference_args,
                      calibration = calibration, parallel_args = parallel_args)
    structure(result, class = "mr_exp_calibration")
  }
})
