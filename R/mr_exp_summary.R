#' Inspect an experimental calibrated interval or precision result
#'
#' Read saved estimates, limits and precision decisions without running inference.
#' The returned table is on the native effect scale (for example, HR for Cox
#' and MD for a mean difference). Only log-ratio estimates and bounds are
#' exponentiated. Precision diagnostics always refer to the working coefficient.
#'
#' @param x A result of [mr_exp_forestsearch_ci()], [mr_exp_application_precision()]
#'   or [mr_exp_assess_interval()]. Archived calibration and reporting-chain
#'   objects from the experimental workflow are also supported.
#' @param requested_interval For calibration only, choose `"lower"`, `"upper"`
#'   or `"two-sided"` (default). A precision result uses its recorded request.
#'   To change that request, reassess the diagnostic and reporting records with
#'   [mr_exp_assess_interval()] first. Older lower-bound-only records retain
#'   their original assessment.
#' @param fits Optional list of corresponding native or calibrated fits, named
#'   by the `fit` identifiers in a records-only reassessment. These provide the
#'   learner, rule, membership sizes and effect scale. Without a corresponding
#'   fit, such records are displayed on their saved working coefficient scale.
#' @return A printable list with `intervals`, `requested_interval`, `conditioning`
#'   and, for assessments, the recorded bank `decisions`. The table separates
#'   requested-endpoint availability from numerical precision. A calibration
#'   alone has precision status `"not assessed"`. A reassessment without
#'   matching reserved reporting rows provides decisions and no interval for
#'   the affected fit. Detailed working-scale diagnostics stay in the input.
#' @examples
#' \dontrun{
#' ans <- readRDS("calibrated-fit.rds")
#' mr_exp_summary(ans, requested_interval = "upper")
#' }
#' @export
mr_exp_summary <- function(x, requested_interval = NULL, fits = NULL) {
  final <- x[["final_intervals"]]
  calibration <- x[["final_analysis"]]
  decisions <- x[["decisions"]]
  recorded <- x[["requested_interval"]]
  precision <- !is.null(recorded)
  if (!is.null(x[["intervals"]])) {
    # A compact reporting bundle holds the calibrated analysis one level down.
    if (inherits(x[["analysis"]], "forestsearch")) {
      calibration <- x
    } else if (inherits(x[["analysis"]][["analysis"]], "forestsearch")) {
      calibration <- x[["analysis"]]
      decisions <- x[["decision"]]
      if (is.null(recorded) && "lower_available" %in% names(x$intervals)) recorded <- "lower"
      precision <- !is.null(recorded)
    }
    final <- x[["intervals"]]
  }
  if (is.null(calibration) && is.null(decisions))
    stop("Supply a calibrated analysis, a precision result, or a saved-record assessment.", call. = FALSE)
  request <- requested_interval %||% recorded %||% "two-sided"
  fields <- mr_exp_precision_endpoints(request)
  if (precision && !identical(request, recorded))
    stop("The saved precision request was ", recorded,
         ". Use mr_exp_assess_interval() to assess a different interval.", call. = FALSE)
  result <- list(requested_interval = request, intervals = data.frame(), decisions = decisions,
                 conditioning = paste("Inference keeps the fitted learner and realized candidate family",
                                      "fixed and replays clinical selection within that family."))
  class(result) <- "mr_exp_summary"
  if (is.null(final) || !nrow(final)) return(result)
  stopifnot(all(c("target", "method", fields) %in% names(final)))
  if (!"estimate" %in% names(final)) final$estimate <- NA_real_

  id <- if ("fit" %in% names(final)) as.character(final$fit) else rep("analysis", nrow(final))
  if (!is.null(calibration)) {
    if (!is.null(fits)) stop("This analysis already contains its fitted metadata.", call. = FALSE)
    stopifnot(length(unique(id)) == 1L)
    fits <- stats::setNames(list(calibration), id[1L])
  } else if (!is.null(fits) && (is.null(names(fits)) || anyDuplicated(names(fits)) ||
                                !all(unique(id) %in% names(fits)))) {
    stop("Name the corresponding fits by their reporting-table fit identifiers.", call. = FALSE)
  }
  ids <- unique(id)
  meta <- do.call(rbind, lapply(ids, function(key) mr_exp_summary_metadata(fits[[key]], key)))
  table <- meta[match(id, meta$fit), , drop = FALSE]
  # Archives may use the same fit ID for distinct datasets. Where possible,
  # check the fixed unadjusted centers before applying user-supplied metadata.
  if (is.null(calibration) && !is.null(fits)) {
    match_center <- ifelse(final$target == "selected", table$selected_center, table$complement_center)
    check <- final$method == "Naive unadjusted" & is.finite(final$estimate) & is.finite(match_center)
    if (any(abs(final$estimate[check] - match_center[check]) >
            1e-10 * pmax(1, abs(match_center[check]))))
      stop("Supplied fit metadata disagree with the saved unadjusted estimate.", call. = FALSE)
  }
  table$selected_center <- table$complement_center <- NULL
  ratio <- table$log_scale
  table$log_scale <- NULL
  method <- as.character(final$method)
  labels <- c("Naive unadjusted" = "Unadjusted", "Original normal MR-IJ" = "MR-IJ normal",
              calibrated_ordinary = "calibrated ordinary", calibrated_ij = "calibrated IJ")
  known <- method %in% names(labels)
  method[known] <- unname(labels[method[known]])
  table$target <- as.character(final$target)
  table$method <- method
  for (field in c("estimate", fields)) {
    value <- final[[field]]
    value[ratio] <- exp(value[ratio])
    display_name <- sub("_95.*$", "", field)
    table[[display_name]] <- value
  }

  available <- Reduce(`&`, lapply(final[fields], is.finite))
  status <- rep("not assessed", nrow(table))
  if (precision) {
    if ("requested_precision_status" %in% names(final)) {
      stopifnot(all(final$requested_interval == request), identical(final$requested_available, available))
      available <- final$requested_available
      status <- as.character(final$requested_precision_status)
    } else {
      # The original continuous study saved a lower-only assessment.
      stopifnot(identical(request, "lower"), identical(final$lower_available, available))
      key <- function(df) do.call(paste, c(as.list(df[c("fit", "rung", "target", "method")]), sep = "\r"))
      idx <- match(key(final), key(x$precision))
      stopifnot(!anyNA(idx))
      status <- as.character(x$precision$status[idx])
    }
  }
  table$requested_available <- available
  table$precision_status <- status
  reason <- as.character(final[["reason"]] %||% rep(NA_character_, nrow(table)))
  missing_reason <- !available & (is.na(reason) | !nzchar(reason))
  reason[missing_reason] <- paste("Requested", request, "95% limit unavailable in the saved result.")
  table$reason <- ifelse(available, NA_character_, reason)
  rownames(table) <- NULL
  result$intervals <- table
  result
}

mr_exp_summary_metadata <- function(x, key) {
  if (!is.null(x) && !inherits(x, "forestsearch") &&
      !inherits(x[["analysis"]], "forestsearch") && !is.null(x[["analysis"]][["members"]])) {
    x <- x[["analysis"]]
  }
  native <- if (inherits(x, "forestsearch")) x else x[["analysis"]]
  if (!is.null(x) && !inherits(native, "forestsearch"))
    stop("Expected the corresponding native or calibrated fit for ", key, ".", call. = FALSE)
  mr <- native[["mr_inference"]]
  measure <- mr$measure %||% native$effect_measure
  if (is.null(measure) && identical(native$outcome_type, "survival")) measure <- "HR"
  log_scale <- isTRUE(mr$log_scale) || isTRUE(measure %in% c("HR", "RR", "OR", "IRR"))
  measure <- measure %||% if (log_scale) "ratio" else "working coefficient"
  members <- x[["members"]]
  flags <- native$grp.consistency$sg.harm.id
  sizes <- c(selected = NA_integer_, complement = NA_integer_)
  if (all(names(sizes) %in% names(members))) {
    sizes[] <- lengths(members[names(sizes)])
  } else if (length(flags)) {
    sizes[] <- c(sum(flags == 1L), sum(flags != 1L))
  }
  rule <- native$sg.harm
  center <- function(block) {
    est <- block$naive$est
    if (!length(est)) return(NA_real_)
    if (log_scale) log(est) else est
  }
  method <- native[["subgroup_method"]] %||% native$args_call_all$subgroup_method
  learner <- if (identical(method, "consistency")) "Forest search" else toupper(method %||% NA_character_)
  data.frame(fit = key, learner = learner,
             selected_rule = if (length(rule)) paste(rule, collapse = " & ") else NA_character_,
             n_selected = unname(sizes["selected"]), n_complement = unname(sizes["complement"]),
             measure = measure, log_scale = log_scale, selected_center = center(mr),
             complement_center = center(mr$complement), stringsAsFactors = FALSE)
}

#' @export
summary.mr_exp_calibration <- function(object, ...) mr_exp_summary(object, ...)

#' @export
summary.mr_exp_precision <- function(object, ...) mr_exp_summary(object, ...)

#' @export
summary.mr_exp_assessment <- function(object, ...) mr_exp_summary(object, ...)

#' @export
print.mr_exp_calibration <- function(x, ...) {
  print(mr_exp_summary(x), ...)
  invisible(x)
}

#' @export
print.mr_exp_precision <- print.mr_exp_calibration

#' @export
print.mr_exp_assessment <- print.mr_exp_calibration

#' @export
print.mr_exp_summary <- function(x, digits = 3L, ...) {
  cat(x$requested_interval, "95% intervals\n")
  cat(x$conditioning, "\n", sep = "")
  if (!is.null(x$decisions)) {
    print.data.frame(x$decisions[c("fit", "reporting_rung", "status", "reporting_result")],
                     row.names = FALSE)
  }
  d <- x$intervals
  for (id in unique(d$fit)) {
    sub <- d[d$fit == id, , drop = FALSE]
    meta <- sub[1L, ]
    label <- if (is.na(meta$learner) || identical(id, meta$learner)) id else
      paste(id, meta$learner, sep = " | ")
    cat("\n", label, " | ", meta$measure, "\n", sep = "")
    if (is.na(meta$learner) && is.na(meta$n_selected)) {
      cat("Learner, rule and membership counts were not recorded in these rows.\n")
    } else {
      cat("Selected rule: ", meta$selected_rule, " (", meta$n_selected, " selected, ",
          meta$n_complement, " complement subjects)\n", sep = "")
    }
    columns <- c("target", "method", "estimate", intersect(c("lower", "upper"), names(sub)),
                 "requested_available", "precision_status")
    if (any(!sub$requested_available)) columns <- c(columns, "reason")
    shown <- sub[columns]
    names(shown)[names(shown) == "requested_available"] <- "available"
    names(shown)[names(shown) == "precision_status"] <- "precision"
    print.data.frame(shown, row.names = FALSE, digits = digits, ...)
  }
  invisible(x)
}
