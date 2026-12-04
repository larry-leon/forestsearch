# Score the trial-level records after the native analyses have returned.
table1_learners <- c("GRF", "DINA")
table1_targets <- c("selected", "complement")
table1_methods <- c("Unadjusted", "MR-IJ normal", "Calibrated IJ", "Calibrated ordinary")
table1_gaps <- c(-1L, 0L, 1L)

table1_validate_records <- function(records, final = TRUE) {
  required <- c("k", "replicate_id", "learner", "target", "method", "selection",
                "n_selected", "n_target", "truth", "unadjusted", "mr", "lower_95", "reason")
  stopifnot(is.data.frame(records), all(required %in% names(records)), nrow(records) > 0L)
  x <- records
  stopifnot(!anyNA(x$replicate_id), all(x$replicate_id == as.integer(x$replicate_id)),
            all(x$replicate_id >= 1L & x$replicate_id <= 10000L),
            all(x$k %in% table1_gaps), all(table1_gaps %in% x$k),
            all(x$learner %in% table1_learners), all(x$target %in% table1_targets),
            all(x$method %in% table1_methods),
            all(x$selection %in% c("g1", "g2", "other", "none", "error")))
  for (field in c("n_selected", "n_target", "truth", "unadjusted", "mr", "lower_95"))
    if (!is.numeric(x[[field]])) stop("Nonnumeric checkpoint field: ", field)

  ord <- order(x$k, x$replicate_id, match(x$learner, table1_learners),
               match(x$target, table1_targets), match(x$method, table1_methods))
  x <- x[ord, , drop = FALSE]
  # Each attempt, including a failed analysis, must supply both learners,
  # both targets, and all four methods. A duplicate cannot replace a missing row.
  first <- !duplicated(x[c("k", "replicate_id")])
  trials <- x[first, c("k", "replicate_id"), drop = FALSE]
  expected <- nrow(trials) * 16L
  stopifnot(nrow(x) == expected, !anyDuplicated(x[c("k","replicate_id","learner","target","method")]),
            all(x$k == rep(trials$k, each = 16L)),
            all(x$replicate_id == rep(trials$replicate_id, each = 16L)))
  if (final && !all(tabulate(match(trials$k, table1_gaps), 3L) == 10000L))
    stop("Final tables require 10,000 paired trial IDs at every k.")

  same_with_missing <- function(values, copies) {
    repeated <- rep(values[seq.int(1L, length(values), by = copies)], each = copies)
    identical(unname(values), unname(repeated))
  }
  stopifnot(same_with_missing(x$selection, 8L), same_with_missing(x$n_selected, 8L))
  for (field in c("n_target", "truth", "unadjusted", "mr"))
    if (!same_with_missing(x[[field]], 4L)) stop("Methods disagree on ", field)
  chosen <- x$selection %in% c("g1", "g2", "other")
  stopifnot(all(is.finite(x$n_selected)), all(is.finite(x$n_target)),
            all(x$n_selected[chosen] >= 60L & x$n_selected[chosen] <= 400L),
            all(x$n_selected[x$selection == "g1"] == 60L),
            all(x$n_selected[x$selection == "g2"] == 100L),
            all(x$n_selected[!chosen] == 0L), all(x$n_target[!chosen] == 0L),
            all(x$n_target[chosen] == ifelse(x$target[chosen] == "selected",
                                              x$n_selected[chosen], 400L - x$n_selected[chosen])),
            !any(is.finite(x$truth[x$n_target == 0L])),
            !any(is.finite(x$lower_95[!chosen])),
            all(!is.na(x$reason[!is.finite(x$lower_95)])),
            all(nzchar(trimws(x$reason[!is.finite(x$lower_95)]))))
  x
}

table1_summarise <- function(records, final = TRUE) {
  x <- table1_validate_records(records, final)
  summaries <- selections <- availability <- nonreturns <- list()
  for (gap in table1_gaps) for (learner_name in table1_learners) {
    group <- x[x$k == gap & x$learner == learner_name, , drop = FALSE]
    cohort <- group[group$target == "selected" & group$method == "Unadjusted", , drop = FALSE]
    chosen <- cohort$selection %in% c("g1", "g2", "other")
    n <- nrow(cohort)
    n_selected <- sum(chosen)
    selections[[length(selections) + 1L]] <- data.frame(
      k = gap, learner = learner_name, n_attempted = n, n_selected = n_selected,
      n_g1 = sum(cohort$selection == "g1"), n_g2 = sum(cohort$selection == "g2"),
      n_other = sum(cohort$selection == "other"), n_none = sum(cohort$selection == "none"),
      n_error = sum(cohort$selection == "error"),
      mean_selected_size = if (n_selected) mean(cohort$n_selected[chosen]) else NA_real_
    )

    add <- function(target, metric, method, values, why = rep(NA_character_, n), percent = FALSE) {
      ok <- is.finite(values)
      m <- sum(ok)
      estimate <- if (m) mean(values[ok]) else NA_real_
      if (percent) {
        se <- if (m) 100 * sqrt(estimate * (1 - estimate) / m) else NA_real_
        estimate <- 100 * estimate
      } else se <- if (m > 1L) sd(values[ok]) / sqrt(m) else NA_real_
      key <- data.frame(k = gap, learner = learner_name, target, metric, method)
      summaries[[length(summaries) + 1L]] <<- cbind(key, data.frame(
        estimate, mcse = se, n_attempted = n, n_selected, n_valid = m,
        n_nonreturn = n - m, n_missing_among_selected = sum(chosen & !ok),
        n_success = if (percent) sum(values[ok]) else NA_integer_
      ))
      if (any(!ok)) {
        reasons <- why[!ok]
        stopifnot(!anyNA(reasons), all(nzchar(reasons)))
        counts <- table(reasons)
        nonreturns[[length(nonreturns) + 1L]] <<- cbind(
          key[rep(1L, length(counts)), , drop = FALSE],
          data.frame(reason = names(counts), n = as.integer(counts)))
      }
    }
    for (selection in c("g1", "g2", "other"))
      add("selected", "selection_probability", selection, as.numeric(cohort$selection == selection),
          percent = TRUE)
    no_result <- ifelse(cohort$selection == "error", paste("Analysis error:", cohort$reason),
                        "No subgroup selected")
    add("selected", "mean_selected_size", "selected", ifelse(chosen, cohort$n_selected, NA_real_), no_result)

    for (target_name in table1_targets) {
      target_rows <- group[group$target == target_name, , drop = FALSE]
      for (method_name in table1_methods) {
        z <- target_rows[target_rows$method == method_name, , drop = FALSE]
        stopifnot(identical(z$replicate_id, cohort$replicate_id))
        lower <- is.finite(z$lower_95)
        truth <- chosen & is.finite(z$truth)
        naive <- chosen & is.finite(z$unadjusted)
        mr <- chosen & is.finite(z$mr)
        eligible_coverage <- lower & truth
        eligible_distance <- lower & naive
        covered <- z$lower_95 <= z$truth
        reasons <- ifelse(!chosen, no_result, z$reason)
        if (any(!lower)) {
          counts <- table(z$reason[!lower])
          nonreturns[[length(nonreturns) + 1L]] <- data.frame(
            k = gap, learner = learner_name, target = target_name,
            metric = "lower_availability", method = method_name,
            reason = names(counts), n = as.integer(counts))
        }
        finite_reason <- function(ok, fallback) {
          ifelse(!chosen, no_result, ifelse(!ok, fallback, reasons))
        }
        if (method_name %in% c("Unadjusted","MR-IJ normal")) {
          direct <- method_name == "Unadjusted"
          point <- if (direct) z$unadjusted else z$mr
          point_name <- if (direct) "Unadjusted" else "MR"
          why <- ifelse(!chosen, no_result, ifelse(!truth, "No target truth (empty reporting set)",
                        paste("No finite", point_name, "point estimate")))
          add(target_name, "bias", point_name,
              ifelse(truth & is.finite(point), point - z$truth, NA_real_), why)
        }
        add(target_name, "lower_coverage", method_name,
            ifelse(eligible_coverage, as.numeric(covered), NA_real_),
            finite_reason(truth, "No target truth (empty reporting set)"), percent = TRUE)
        add(target_name, "lower_distance", method_name,
            ifelse(eligible_distance, z$unadjusted - z$lower_95, NA_real_),
            finite_reason(naive, "No finite unadjusted point estimate"))

        availability[[length(availability) + 1L]] <- data.frame(
          k = gap, learner = learner_name, target = target_name, method = method_name,
          n_attempted = n, n_selected, n_finite_truth = sum(truth), n_finite_unadjusted = sum(naive),
          n_finite_mr = sum(mr), n_finite_lower = sum(lower), n_lower_missing = sum(!lower),
          n_coverage = sum(eligible_coverage), n_covered = sum(covered[eligible_coverage]),
          n_distance = sum(eligible_distance), n_missing_lower_among_selected = sum(chosen & !lower)
        )
      }
    }
  }
  empty <- data.frame(k=integer(), learner=character(), target=character(), metric=character(),
                      method=character(), reason=character(), n=integer())
  list(summary = do.call(rbind, summaries), selection = do.call(rbind, selections),
       availability = do.call(rbind, availability),
       nonreturns = if (length(nonreturns)) do.call(rbind, nonreturns) else empty)
}

# Every row in a checkpoint must belong to its named trial. Completeness
# across checkpoints and the method-level record contract are verified above.
table1_read_records <- function(path, final = TRUE, through = NULL) {
  if (!dir.exists(path)) {
    if (!file.exists(path)) stop("No checkpoint directory or packed RDS at ", path)
    records <- readRDS(path)
    if (!is.null(through)) stop("Choose a checkpoint directory for an ID-prefix extract.")
    return(records)
  }
  groups <- list()
  for (gap in table1_gaps) {
    gap_dir <- file.path(path, c("k_m1", "k_0", "k_p1")[match(gap, table1_gaps)])
    paths <- list.files(gap_dir, "^rep_[0-9]{5}\\.rds$", full.names = TRUE)
    ids <- as.integer(substr(basename(paths), 5L, 9L))
    if (!is.null(through)) {
      keep <- ids <= through
      ids <- ids[keep]
      paths <- paths[keep]
      if (!identical(ids, seq_len(through))) stop("Incomplete ID prefix at k = ", gap)
    }
    if (!length(ids)) stop("No completed checkpoints at k = ", gap)
    if (final && !identical(ids, seq_len(10000L)))
      stop("Final tables require checkpoints 1 to 10000 at k = ", gap,
           ". Found ", length(ids), ".")
    for (indices in split(seq_along(paths), ceiling(seq_along(paths) / 250))) {
      chunk <- lapply(indices, function(i) {
        x <- readRDS(paths[i])
        if (!is.data.frame(x) || nrow(x) != 16L || !all(c("k","replicate_id") %in% names(x)) ||
            !all(x$k == gap) || !all(x$replicate_id == ids[i]))
          stop("Checkpoint disagrees with its trial identity: ", paths[i])
        x
      })
      groups[[length(groups) + 1L]] <- do.call(rbind, chunk)
    }
  }
  result <- do.call(rbind, groups)
  rownames(result) <- NULL
  result
}

table1_fragment <- function(summary, learner, preview = FALSE) {
  z <- summary[summary$learner == learner & summary$target == "selected", , drop = FALSE]
  row <- function(metric, method, label, decimal = FALSE) {
    q <- z[z$metric == metric & z$method == method, , drop = FALSE]
    stopifnot(nrow(q) == 3L, setequal(q$k, table1_gaps))
    x <- q$estimate[match(table1_gaps, q$k)]
    values <- if (decimal) sprintf("%.1f", x) else {
      sub("\\.$", "", trimws(formatC(x, digits = 2L, format = "fg", flag = "#")))
    }
    values[!is.finite(x)] <- "—"
    paste0("| ", label, " | ", paste(values, collapse = " | "), " |")
  }
  panel <- function(label) paste0("| *", label, "* |  |  |  |")
  c(if (preview) c(paste0("**", learner, " interim checkpoint summary.**"), ""),
    "| Quantity | $k=-1$ | $k=0$ | $k=+1$ |", "|:---|---:|---:|---:|",
    panel("Selection probability (%)"),
    row("selection_probability", "g1", "Biomarker positive ($g_1$, $n=60$)", TRUE),
    row("selection_probability", "g2", "Age $\\leq 65$ ($g_2$, $n=100$)", TRUE),
    row("selection_probability", "other", "Other selected subgroup", TRUE),
    row("mean_selected_size", "selected", "Mean selected size", TRUE),
    panel("Bias"),
    row("bias", "Unadjusted", "Unadjusted"), row("bias", "MR", "MR"),
    panel("Lower-bound coverage (%)"),
    vapply(table1_methods, function(m) row("lower_coverage", m, m, TRUE), character(1)),
    panel("Mean distance below unadjusted estimate"),
    vapply(table1_methods, function(m) row("lower_distance", m, m), character(1)))
}

# Seventeen digits preserve double-precision results on a CSV round-trip.
table1_write_csv <- function(x, path) {
  for (name in names(x)) {
    v <- x[[name]]
    if (is.double(v)) x[[name]] <- ifelse(is.finite(v), sprintf("%.17g", v), NA_character_)
  }
  write.csv(x, path, row.names = FALSE, na = "")
}

table1_export <- function(input, destination, final = TRUE, through = NULL) {
  records <- table1_read_records(input, final, through)
  metrics <- table1_summarise(records, final)
  results <- file.path(destination, "results")
  if (!final && file.exists(file.path(results, "production_records.rds")))
    stop("Choose a separate output directory for interim results.")
  dir.create(results, recursive = TRUE, showWarnings = FALSE)
  for (name in names(metrics))
    table1_write_csv(metrics[[name]], file.path(results, paste0(name, ".csv")))
  for (learner in table1_learners) {
    filename <- paste0("table_", tolower(learner), ".qmd")
    writeLines(table1_fragment(metrics$summary, learner, preview = !final),
               file.path(destination, filename), useBytes = TRUE)
  }
  if (final || !is.null(through)) {
    packed <- file.path(results, if (final) "production_records.rds" else "checkpoint_records.rds")
    if (!identical(normalizePath(input), normalizePath(packed, mustWork = FALSE))) {
      temp <- tempfile(pattern = ".production_records_", tmpdir = results)
      on.exit(unlink(temp), add = TRUE)
      saveRDS(records, temp, version = 3L)
      stopifnot(identical(records, readRDS(temp)), file.rename(temp, packed))
    }
  }
  cat(if (final) "Final" else "Interim", "summary from", nrow(records) / 16L,
      "paired trial checkpoints. Results saved in", normalizePath(destination), "\n")
  invisible(metrics)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  preview <- length(args) && identical(args[[1L]], "--preview")
  if (preview) args <- args[-1L]
  through <- NULL
  if (preview && length(args) && grepl("^--through=[0-9]+$", args[[1L]])) {
    through <- as.integer(sub("^--through=", "", args[[1L]]))
    stopifnot(through >= 1L, through < 10000L)
    args <- args[-1L]
  }
  if (length(args) > 2L)
    stop("Usage: aggregate.R [--preview [--through=N]] [CHECKPOINTS_OR_PACKED_RDS] [OUTPUT_DIR]")
  study <- "development_experimental/learner_table1_2026-12-03"
  input <- if (length(args)) args[1L] else file.path(study, "campaign", "checkpoints")
  destination <- if (length(args) > 1L) args[2L] else if (preview) file.path(study, "campaign", "preview") else study
  if (preview && identical(normalizePath(destination, mustWork = FALSE), normalizePath(study)))
    stop("Choose a separate directory for an interim summary.")
  table1_export(input, destination, final = !preview, through = through)
}
