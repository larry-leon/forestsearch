# Run the installed/local forestsearch implementation with its own fit, candidate
# construction, MR options and outputs. The local function bindings expose
# inputs normally discarded by the public DINA and GRF branches. Each binding
# belongs to this call; the package namespace and other analyses are untouched.
mr_exp_native_runtime <- function(observed_bank, id_name, forest = FALSE) {
  ns <- asNamespace("forestsearch")
  scope <- new.env(parent = ns)
  saved <- new.env(parent = emptyenv())
  local_native <- function(name) {
    fun <- get(name, envir = ns, inherits = FALSE)
    environment(fun) <- scope
    fun
  }
  search <- local_native("forestsearch")
  apply_mr <- local_native(".fs_apply_mr")
  scope$fs_mr_inference <- local_native("fs_mr_inference")
  scope$.fs_apply_mr <- function(...) {
    saved$context <- list(...)
    apply_mr(...)
  }
  scope$.fs_mr_assemble <- function(df, candidates, spec) {
    # The consistency path calls fs_mr_inference directly. Its assembly
    # happens in that call's own frame, before its MR winners and complement
    # columns exist. Read the completed frame after the search returns.
    if (forest) saved$forest_frame <- parent.frame()
    saved$assembled <- ns$.fs_mr_assemble(df, candidates, spec)
    saved$assembled
  }
  scope$.fs_mr_multipliers <- function(n, draws, type) {
    # Consume exactly the native stream even when the user pairs the analysis
    # to an explicit bank. Optional field/diagnostic streams then start at the
    # same position as in the native call.
    bank <- ns$.fs_mr_multipliers(n, draws, type)
    if (!is.null(observed_bank)) {
      if (!identical(type, "gaussian") || !is.matrix(observed_bank) ||
          !is.numeric(observed_bank) || !identical(dim(observed_bank), dim(bank)) ||
          any(!is.finite(observed_bank))) {
        saved$bank_error <- paste("observed_bank requires Gaussian MR and a finite",
                                  "subject-by-draw matrix of the native dimensions")
        stop(saved$bank_error, call. = FALSE)
      }
      df <- if (forest) saved$forest_frame$df else saved$context$df
      ids <- if (forest) df$id else df[[saved$id_name]]
      if (is.null(ids)) ids <- if ("id" %in% names(df)) df$id else seq_len(n)
      if (!is.null(rownames(observed_bank)) &&
          !identical(rownames(observed_bank), as.character(ids))) {
        saved$bank_error <- "observed_bank row names must match native subject IDs in analysis order"
        stop(saved$bank_error, call. = FALSE)
      }
      bank <- observed_bank
    }
    if (!forest) saved$bank <- bank
    bank
  }
  # The package rejects MR for native-statistic DINA, DR-ranked GRF and the
  # GRF policy tree. Preserve those identifiers using the package's own
  # decision and message. Other native input errors propagate normally.
  scope$.validate_mr_configuration <- function(config, context) {
    tryCatch(ns$.validate_mr_configuration(config, context), error = function(e) {
      stop(errorCondition(conditionMessage(e), class = "mr_exp_identifier_refusal"))
    })
  }
  saved$id_name <- id_name
  list(search = search, apply = scope$.fs_apply_mr, saved = saved)
}

mr_exp_native_reference <- function(args, observed_bank = NULL) {
  id_name <- if (is.null(args$id.name)) "id" else args$id.name
  forest <- identical(args$subgroup_method, "consistency")
  runtime <- mr_exp_native_runtime(observed_bank, id_name, forest)
  saved <- runtime$saved
  warnings <- character()
  run <- function(arguments) {
    withCallingHandlers(do.call(runtime$search, arguments), warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
    })
  }
  reason <- NULL
  analysis <- tryCatch(run(args), mr_exp_identifier_refusal = function(e) {
    reason <<- conditionMessage(e)
    args$mr_inference <- FALSE
    run(args)
  })
  if (!is.null(saved$bank_error)) stop(saved$bank_error, call. = FALSE)

  if (forest) {
    context <- NULL
    frame <- saved$forest_frame
    if (is.environment(frame)) {
      fields <- c("df", "candidates", "spec", "selected_members", "admission",
                  "effect_neighborhood", "asm", "sel", "t_g", "digits",
                  "include_complement", "winset", "Bc", "bh_c", "sdv_c")
      context <- mget(intersect(fields, ls(frame, all.names = TRUE)), frame, inherits = FALSE)
      context$mr_inference_args <- analysis$args_call_all$mr_inference_args
    }
    ref <- mr_exp_native_record(analysis, context, warnings = warnings, reason = reason)
    # Keep nonselection explicit. Native selected-target MR provides no ITT
    # inference for the whole cohort in this case.
    if (!length(ref$members$selected)) ref$members$complement <- seq_along(ref$subject_id)
    return(ref)
  }
  mr_exp_native_record(analysis, saved$context, saved$assembled, saved$bank, warnings, reason)
}

# Extract native outputs identically for a new run and a previously saved fit.
mr_exp_native_record <- function(analysis, context = NULL, assembled = NULL,
                                 observed_bank = NULL, warnings = character(), reason = NULL) {
  ns <- asNamespace("forestsearch")
  mr <- analysis[["mr_inference"]]
  config <- analysis$args_call_all
  df <- analysis$df.est
  flags <- analysis$grp.consistency$sg.harm.id
  selected <- which(flags == 1L)
  members <- list(selected = selected, complement = if (length(selected))
    setdiff(seq_along(flags), selected) else integer())
  columns <- if (is.null(df)) config$df.analysis else df
  id_name <- if (is.null(config$id.name)) "id" else config$id.name
  ids <- columns[[id_name]]
  if (is.null(ids)) ids <- if ("id" %in% names(columns)) columns$id else seq_len(NROW(columns))
  if (is.null(reason)) {
    if (is.null(mr) && identical(config$mr_inference, FALSE))
      reason <- "Native MR was disabled (mr_inference = FALSE)."
    else if (!length(selected)) reason <- if (length(analysis$error_log$message)) {
      analysis$error_log$message
    } else "The native identifier selected no subgroup."
    else if (!is.null(mr$note)) reason <- mr$note
    else if (is.null(mr)) {
      messages <- warnings[startsWith(warnings, "mr_inference (")]
      reason <- if (length(messages)) tail(messages, 1L) else "The native analysis returned no MR fit."
    }
  }
  spec <- context$spec
  if (is.null(spec) && length(selected) && is.data.frame(df) && length(analysis$outcome_type)) {
    survival <- identical(analysis$outcome_type, "survival")
    spec <- ns$.fs_mr_spec(analysis$outcome_type, if (survival) "HR" else analysis$effect_measure,
                           config$treat.name, config$outcome.name, config$event.name,
                           config$offset.name, config$adjust_covariates,
                           if (survival) TRUE else config$adverse_outcome, df)
  }
  intervals <- mr_exp_native_intervals(analysis, spec, members, reason)
  list(analysis = analysis, context = context, assembled = assembled, spec = spec,
       observed_bank = observed_bank, native_mr_reason = reason, replay_reason = NULL,
       native_mr_added = FALSE, warnings = warnings,
       members = members, subject_id = as.character(ids), intervals = intervals)
}

# Older native fits may predate side-by-side storage of the IJ residuals.
# Reuse the reported IJ scale only when its configuration identifies two-term.
mr_exp_native_two_term_se <- function(mr, block, options = list()) {
  se <- block$debiased$se_ij_two_term
  if (is.numeric(se) && length(se) == 1L && is.finite(se)) return(unname(se))
  residual <- mr$ij_residual
  if (is.null(residual)) residual <- options$ij_residual
  ci <- mr$ci_method
  if (is.null(ci)) ci <- options$ci_method
  two_term <- identical(residual, "two_term") ||
    (is.null(residual) && length(ci) == 1L && ci %in% c("ij", "field"))
  se <- block$debiased$se_ij
  if (two_term && is.numeric(se) && length(se) == 1L && is.finite(se)) unname(se) else NA_real_
}

# Tabulate the native estimates and limits on the internal coefficient scale.
# The original fitted object retains all native field, joint and optional
# diagnostics. Normal one-sided bounds use the same native center and SE.
mr_exp_native_intervals <- function(analysis, spec, members, native_reason, fixed_ordinary = NULL) {
  mr <- analysis[["mr_inference"]]
  options <- analysis$args_call_all$mr_inference_args
  pieces <- getFromNamespace(".fs_mr_pieces", "forestsearch")
  num <- function(x) if (is.numeric(x) && length(x) == 1L) unname(x) else NA_real_
  measures <- c("HR", "OR", "RR", "IRR")
  ratio <- isTRUE(mr$log_scale) || isTRUE(mr$measure %in% measures) ||
    isTRUE(spec$effect_measure %in% measures)
  work <- function(x) if (ratio) log(num(x)) else num(x)
  bounds <- function(mean, se) mean + stats::qnorm(c(.05, .95, .025, .975)) * se
  row <- function(target, method, estimate, limits, note) {
    data.frame(target = target, method = method, estimate = estimate, lower_95 = limits[1],
               upper_95 = limits[2], lower_95_two_sided = limits[3],
               upper_95_two_sided = limits[4], reason = if (all(is.finite(limits))) NA_character_
                 else if (length(note)) note else "Native endpoints are unavailable for this target.",
               source = "native", stringsAsFactors = FALSE)
  }
  rows <- list()
  for (target in names(members)) {
    block <- if (target == "selected") mr else mr$complement
    note <- native_reason
    if (!length(note)) note <- block[["note"]]
    if (!length(note) && target == "complement" && identical(options$include_complement, FALSE))
      note <- "Native MR was requested for the selected subgroup only (include_complement = FALSE)."

    naive <- block$naive
    center <- work(naive$est)
    se <- num(block$debiased$se_wald)
    naive_note <- note
    if (is.null(naive) && !is.null(fixed_ordinary)) {
      # A fixed-fit bank refresh already has the ordinary clinical result,
      # including its unavailable reason if the reporting set could not be fit.
      saved <- fixed_ordinary[fixed_ordinary$target == target, , drop = FALSE]
      stopifnot(nrow(saved) == 1L, identical(saved$method, "Naive unadjusted"))
    } else if (is.null(naive) && length(members[[target]]) >= 6L && !is.null(spec)) {
      # Identification can succeed when MR is disabled or refused. Use the
      # package's native unadjusted clinical estimator for those observed rows.
      pc <- tryCatch(pieces(analysis$df.est[members[[target]], , drop = FALSE], spec),
                     error = function(e) NULL)
      center <- num(pc$beta_hat)
      se <- num(pc$sigma_D)
      naive_note <- "The native clinical fit or its robust standard error is unavailable."
    } else if (is.null(naive) && length(members$selected)) {
      naive_note <- "Fewer than six subjects in the native clinical reporting set."
    }
    limits <- bounds(center, se)
    if (!is.null(naive)) limits[3:4] <- c(work(naive$lower), work(naive$upper))
    rows[[length(rows) + 1L]] <- if (is.null(naive) && !is.null(fixed_ordinary)) saved else
      row(target, "Naive unadjusted", center, limits, naive_note)

    deb <- block$debiased
    center <- work(deb$est)
    residual <- mr$ij_residual
    if (is.null(residual)) residual <- options$ij_residual
    # Older native fits predate the optional winner-only residual. As in
    # mr_values(), a missing residual selector on an IJ/field fit denotes the
    # original two-term computation. A recorded alternative takes precedence.
    ci <- mr$ci_method
    if (is.null(ci)) ci <- options$ci_method
    known_two_term <- identical(residual, "two_term") ||
      (is.null(residual) && length(ci) == 1L && ci %in% c("ij", "field"))
    original_se <- mr_exp_native_two_term_se(mr, block, options)
    original <- bounds(center, original_se)
    configured <- !is.null(deb) && length(ci) == 1L && ci %in% c("ij", "field") && known_two_term
    if (configured) original[c(1, 3, 4)] <- c(work(deb$lower_1s), work(deb$lower), work(deb$upper))
    if (is.null(note) && !is.finite(center)) note <- "No finite native MR center for this target."
    ij_note <- if (!length(note) && !is.finite(original_se))
      "The saved native fit does not identify the original two-term IJ scale." else note
    rows[[length(rows) + 1L]] <- row(target, "Original normal MR-IJ", center, original, ij_note)
    if (!configured && (!is.null(deb) || identical(ci, "wald") ||
                        (length(residual) == 1L && residual %in% c("winner", "winner_floor")))) {
      method <- if (identical(ci, "wald")) "Native MR Wald" else
        if (length(residual) == 1L && residual %in% c("winner", "winner_floor"))
          paste("Native MR-IJ", residual) else "Native reported MR interval"
      limits <- bounds(center, num(deb$se))
      limits[c(1, 3, 4)] <- c(work(deb$lower_1s), work(deb$lower), work(deb$upper))
      rows[[length(rows) + 1L]] <- row(target, method, center, limits, note)
    }
    if (identical(options$ci_method, "field") || identical(mr$ci_method, "field")) {
      field <- if (target == "selected") mr$field else mr$field$complement
      limits <- c(work(field$lower_1s), work(field$upper_1s), work(field$lower_2s), work(field$upper_2s))
      field_note <- if (length(note)) note else if (length(field$note)) field$note else
        if (target == "complement" && identical(options$field_complement, FALSE))
          "The complement field was disabled (field_complement = FALSE)."
        else if (target == "selected" && any(is.finite(limits)))
          "The native selected-subgroup field reports a one-sided lower bound and two-sided limits."
        else "The native field supplied no usable limits for this target."
      # The native field reports its own second-stage point est2 alongside
      # its quantile limits. The original MR point is carried by its IJ row.
      rows[[length(rows) + 1L]] <- row(target, "Native field", work(field$est2), limits, field_note)
    }
  }
  do.call(rbind, rows)
}

# Reuse a native saved fit without rerunning its identifier. The DINA and GRF
# selectors store the exact table they passed to native MR in out_sg$candidates.
# The calibration caller checks the reconstructed draw winners (when saved),
# both bias terms, usable counts, MR centers and IJ scales against the stored
# results before using a recovered bank. The original fit is always returned.
mr_exp_native_from_fit <- function(fit, observed_bank = NULL, mr_inference_args = NULL,
                                   context_only = FALSE) {
  if (!inherits(fit, "forestsearch") ||
      !isTRUE(fit$subgroup_method %in% c("dina", "grf")))
    stop("A saved DINA or GRF forestsearch fit is required.", call. = FALSE)
  ns <- asNamespace("forestsearch")
  config <- fit$args_call_all
  out <- mr_exp_native_record(fit)
  mr <- fit[["mr_inference"]]
  attach_mr <- !is.null(mr_inference_args)
  defer <- function(reason) {
    out$replay_reason <- reason
    if (attach_mr && is.null(mr)) {
      out$native_mr_reason <- reason
      missing <- out$intervals$method != "Naive unadjusted" & !is.finite(out$intervals$estimate)
      out$intervals$reason[missing] <- reason
    }
    out
  }
  if (attach_mr && !is.null(mr))
    stop("The fit already has native MR results. Omit mr_inference_args to use them.", call. = FALSE)
  if (!attach_mr && (is.null(mr) || length(out$native_mr_reason))) return(out)
  if (!length(out$members$selected)) return(defer("The native identifier selected no subgroup."))
  if (!attach_mr && !identical(mr$settings$multiplier, "gaussian"))
    return(defer("The stored native MR fit used non-Gaussian multipliers."))
  guard <- tryCatch({ ns$.validate_mr_configuration(config); NULL },
                    error = function(e) conditionMessage(e))
  if (!is.null(guard)) return(defer(guard))

  table <- fit$grp.consistency$out_sg$candidates
  df <- fit$df.est
  if (!is.data.frame(df) || length(fit$grp.consistency$sg.harm.id) != nrow(df) || is.null(out$spec))
    return(defer("The saved native analysis frame, clinical specification or subject membership is missing or misaligned."))
  required <- c("v1", "d1", "c1", "v2", "d2", "c2")
  if (!is.data.frame(table) || !all(required %in% names(table)) ||
      is.null(fit$admission) || is.null(config$n.min) || is.null(config$effect_neighborhood))
    return(defer("The saved fit lacks the native candidate table or admission settings."))
  vars <- unique(c(as.character(table$v1), as.character(stats::na.omit(table$v2))))
  if (anyNA(vars) || !all(vars %in% names(df)))
    return(defer("The saved native candidate table refers to unavailable baseline variables."))
  op <- if (identical(fit$subgroup_method, "dina")) ">=" else ">"
  candidates <- tryCatch(ns$.fs_mr_family_from_table(df, table, op_right = op, n_min = config$n.min),
                         error = function(e) e)
  if (inherits(candidates, "error"))
    return(defer(paste("The saved native candidate family could not be reconstructed.",
                       conditionMessage(candidates))))
  context <- list(df = df, candidates = candidates, selected_members = out$members$selected,
                  spec = out$spec, admission = fit$admission,
                  effect_neighborhood = config$effect_neighborhood,
                  reselection_default = ns$.fs_mr_reselection_from_focus(fit$sg_focus, engine = "effect"),
                  selection_rule_default = config$selection_rule,
                  mr_inference_args = config$mr_inference_args, seedit = config$seedit)
  if (context_only) {
    out$context <- context
    return(out)
  }
  if (attach_mr) {
    # The caller explicitly requested a new MR run on this saved selection.
    # Execute the same DINA/GRF native MR hook on the retained candidate table.
    # This operation creates a new returned fit and preserves the input fit.
    ns$.fs_preserve_rng()
    runtime <- mr_exp_native_runtime(observed_bank, config$id.name)
    context$mr_inference_args <- mr_inference_args
    warnings <- character()
    new_mr <- withCallingHandlers(do.call(runtime$apply, context), warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
    })
    if (!is.null(runtime$saved$bank_error)) stop(runtime$saved$bank_error, call. = FALSE)
    fit$mr_inference <- new_mr
    fit$mr_harm_confirmed <- if (is.null(new_mr)) NA else isTRUE(new_mr$harm_flag)
    fit$args_call_all$mr_inference <- TRUE
    fit$args_call_all$mr_inference_args <- mr_inference_args
    out <- mr_exp_native_record(fit, context, runtime$saved$assembled, runtime$saved$bank, warnings)
    out$native_mr_added <- !is.null(new_mr$debiased)
    return(out)
  }
  count <- mr$settings$draws
  n <- nrow(df)
  if (length(count) != 1L || !is.finite(count) || count <= 0)
    return(defer("The saved native MR draw count is unavailable."))
  if (is.null(observed_bank)) {
    if (isTRUE(fit[["mr_precision_explicit_bank"]]))
      return(defer("This native MR result used an explicit precision bank. Supply its original observed_bank."))
    seed <- config$mr_inference_args$seed
    if (is.null(seed)) seed <- config$seedit
    if (is.null(seed))
      return(defer("The saved Gaussian MR fit has no recorded seed. Supply its original observed_bank."))
    ns$.fs_preserve_rng()
    set.seed(seed)
    observed_bank <- ns$.fs_mr_multipliers(n, count, "gaussian")
  }
  if (!is.matrix(observed_bank) || !is.numeric(observed_bank) ||
      !identical(dim(observed_bank), c(as.integer(n), as.integer(count))) ||
      any(!is.finite(observed_bank)) ||
      (!is.null(rownames(observed_bank)) && !identical(rownames(observed_bank), out$subject_id)))
    return(defer("The supplied bank must match the stored native subject order and draw count and contain finite Gaussian multipliers."))

  out$context <- context
  out$observed_bank <- observed_bank
  out
}
