# Independent verification of completed exports. Run from the repository root:
# Rscript development_experimental/learner_table1_2026-12-03/check_results.R OUTPUT_DIR
# Consumes the packed paired data, four summary CSVs and two table fragments.
args <- commandArgs(TRUE)
if (length(args) != 1L) stop("Supply one exported results directory")
directory <- args[[1L]]
results <- file.path(directory, "results")
packs <- list.files(results, "^(checkpoint|production)_records\\.rds$", full.names = TRUE)
stopifnot(length(packs) == 1L)
trial <- readRDS(packs)
read_summary <- function(name) read.csv(file.path(results, paste0(name, ".csv")),
                                        stringsAsFactors = FALSE, na.strings = "")
s <- read_summary("summary")
a <- read_summary("availability")
e <- read_summary("selection")
nonreturns <- read_summary("nonreturns")

key <- function(k, learner, target, metric, method) paste(k, learner, target, metric, method, sep = "/")
s_key <- with(s, key(k, learner, target, metric, method))
a_key <- with(a, key(k, learner, target, "availability", method))
e_key <- with(e, key(k, learner, "selected", "selection", "all"))
methods <- c("Unadjusted", "MR-IJ normal", "Calibrated IJ", "Calibrated ordinary")
learners <- c("GRF", "DINA")
targets <- c("selected", "complement")
stopifnot(nrow(s) == 144L, nrow(a) == 48L, nrow(e) == 6L,
          !anyDuplicated(s_key), !anyDuplicated(a_key), !anyDuplicated(e_key))
equal_numeric <- function(x, y) {
  if (length(x) != length(y) || any(is.na(x) != is.na(y))) return(FALSE)
  keep <- !is.na(x)
  all(x[keep] == y[keep] | abs(x[keep] - y[keep]) <= 2e-12 * pmax(1, abs(y[keep])))
}
check_fields <- function(table, index, expected, label) {
  if (length(index) != 1L || is.na(index)) stop("Missing key: ", label)
  for (column in names(expected))
    if (!equal_numeric(table[[column]][index], expected[[column]]))
      stop("Mismatch at ", label, "/", column, ": saved ", table[[column]][index],
           ", reconstructed ", expected[[column]])
}

# A rule on binary X1 and X2 selects a union of the four strata. The four
# sizes have distinct subset sums. Selected size identifies its membership
# exactly and reconstructs its evaluation truth independently of the saved truth.
sizes <- c(20, 40, 80, 260)
masks <- as.matrix(expand.grid(rep(list(c(0, 1)), 4L)))
selected_sizes <- as.vector(masks %*% sizes)
stopifnot(!anyDuplicated(selected_sizes))
labels <- ifelse(selected_sizes == 60L, "g1", ifelse(selected_sizes == 100L, "g2", "other"))
stopifnot(identical(unname(masks[selected_sizes == 60L, ]), c(1,1,0,0)),
          identical(unname(masks[selected_sizes == 100L, ]), c(1,0,1,0)))

stopifnot(all(trial$k %in% -1:1), all(trial$learner %in% learners),
          all(trial$target %in% targets), all(trial$method %in% methods),
          all(trial$selection %in% c("g1","g2","other","none","error")))
by_cell <- split(seq_len(nrow(trial)), with(trial, paste(k, learner, target, method, sep = "/")))
stopifnot(length(by_cell) == 48L)
cells <- function(k, learner, target, method) {
  ii <- by_cell[[paste(k, learner, target, method, sep = "/")]]
  trial[ii[order(trial$replicate_id[ii])], , drop = FALSE]
}

expected_reasons <- list()
count_reasons <- function(k, learner, target, metric, method, reasons) {
  if (!length(reasons)) return(invisible(NULL))
  if (anyNA(reasons) || any(!nzchar(trimws(reasons)))) stop("A missing value lacks a reason")
  counts <- table(reasons)
  expected_reasons[[length(expected_reasons) + 1L]] <<- data.frame(
    k, learner, target, metric, method, reason = names(counts), n = as.integer(counts))
}
# Normal MCSE uses sample variance; percentage MCSE uses Bernoulli variance.
metric <- function(k, learner, target, name, method, values, chosen, reasons, percent = FALSE) {
  usable <- is.finite(values)
  z <- values[usable]
  n <- length(z)
  av <- if (n) sum(z) / n else NA_real_
  if (percent) {
    successes <- sum(z)
    mcse <- if (n) 100 * sqrt(successes * (n - successes)) / n^1.5 else NA_real_
    av <- 100 * av
  } else {
    successes <- NA_integer_
    mcse <- if (n > 1L) sqrt(sum((z - av)^2) / (n - 1L) / n) else NA_real_
  }
  id <- key(k, learner, target, name, method)
  check_fields(s, match(id, s_key),
               list(estimate = av, mcse = mcse, n_attempted = length(values),
                    n_selected = sum(chosen), n_valid = n, n_nonreturn = length(values) - n,
                    n_missing_among_selected = sum(chosen & !usable), n_success = successes), id)
  count_reasons(k, learner, target, name, method, reasons[!usable])
}

diagnostics <- list()
for (gap in -1:1) {
  gamma <- c(8, 2 + 1.5 * sqrt(8) * max(gap, 0), 3 + 1.25 * sqrt(8) * max(-gap, 0), 1)
  effect_sum <- as.vector(masks %*% (sizes * gamma))
  selections <- list()
  for (learner in learners) {
    base <- cells(gap, learner, "selected", "Unadjusted")
    n <- nrow(base)
    stopifnot(identical(as.integer(base$replicate_id), seq_len(n)), n <= 10000L)
    if (basename(packs) == "production_records.rds") stopifnot(n == 10000L)
    chosen <- base$selection %in% c("g1", "g2", "other")
    group <- match(base$n_selected, selected_sizes)
    stopifnot(!anyNA(group), all(base$n_selected[!chosen] == 0L),
              all(base$n_selected[chosen] >= 60L), all(base$selection[chosen] == labels[group[chosen]]))
    if (learner == "GRF") stopifnot(all(base$n_selected < 400L))
    selections[[learner]] <- base[c("replicate_id", "selection", "n_selected")]
    n_selected <- sum(chosen)
    why_none <- ifelse(base$selection == "error", paste("Analysis error:", base$reason), "No subgroup selected")
    selected_size <- base$n_selected
    selected_size[!chosen] <- NA_integer_
    id <- key(gap, learner, "selected", "selection", "all")
    counts <- as.list(table(factor(base$selection, levels = c("g1", "g2", "other", "none", "error"))))
    names(counts) <- paste0("n_", names(counts))
    check_fields(e, match(id, e_key), c(counts, list(n_attempted = n, n_selected = n_selected,
      mean_selected_size = if (n_selected) sum(selected_size[chosen]) / n_selected else NA_real_)), id)
    for (label in c("g1", "g2", "other"))
      metric(gap, learner, "selected", "selection_probability", label,
             as.integer(base$selection == label), chosen, why_none, TRUE)
    metric(gap, learner, "selected", "mean_selected_size", "selected", selected_size, chosen, why_none)
    for (target in targets) {
      n_target <- if (target == "selected") base$n_selected else 400L - base$n_selected
      n_target[!chosen] <- 0L
      total <- if (target == "selected") effect_sum[group] else sum(sizes * gamma) - effect_sum[group]
      truth <- rep(NA_real_, n)
      truth[n_target > 0L] <- total[n_target > 0L] / n_target[n_target > 0L]
      anchor <- cells(gap, learner, target, "Unadjusted")
      for (method in methods) {
        v <- cells(gap, learner, target, method)
        stopifnot(identical(v$replicate_id, base$replicate_id), identical(v$selection, base$selection),
                  identical(v$n_selected, base$n_selected), all(v$n_target == n_target),
                  equal_numeric(v$truth, truth), identical(v$unadjusted, anchor$unadjusted),
                  identical(v$mr, anchor$mr))
        has_truth <- is.finite(truth)
        has_point <- chosen & is.finite(v$unadjusted)
        has_lower <- is.finite(v$lower_95)
        stopifnot(!any(has_lower & !chosen))
        if (method %in% methods[1:2]) {
          m <- if (method == "Unadjusted") method else "MR"
          point <- if (method == "Unadjusted") v$unadjusted else v$mr
          z <- point - truth
          msg <- ifelse(!chosen, why_none, ifelse(!has_truth, "No target truth (empty reporting set)",
                                                   paste("No finite", m, "point estimate")))
          metric(gap, learner, target, "bias", m, z, chosen, msg)
        }
        valid_cov <- has_lower & has_truth
        # Use the recorded subject-mean truth for the equality comparison after
        # checking it independently. Its last binary digit may differ by summation order.
        cover <- rep(NA_real_, n)
        cover[valid_cov] <- as.numeric(v$lower_95[valid_cov] <= v$truth[valid_cov])
        dist <- rep(NA_real_, n)
        valid_dist <- has_point & has_lower
        dist[valid_dist] <- v$unadjusted[valid_dist] - v$lower_95[valid_dist]
        msg <- ifelse(!chosen, why_none, ifelse(!has_truth, "No target truth (empty reporting set)", v$reason))
        metric(gap, learner, target, "lower_coverage", method, cover, chosen, msg, TRUE)
        msg <- ifelse(!chosen, why_none, ifelse(!has_point, "No finite unadjusted point estimate", v$reason))
        metric(gap, learner, target, "lower_distance", method, dist, chosen, msg)
        count_reasons(gap, learner, target, "lower_availability", method, v$reason[!has_lower])
        id <- key(gap, learner, target, "availability", method)
        check_fields(a, match(id, a_key), list(n_attempted = n, n_selected = n_selected,
          n_finite_truth = sum(has_truth), n_finite_unadjusted = sum(has_point),
          n_finite_mr = sum(chosen & is.finite(v$mr)), n_finite_lower = sum(has_lower),
          n_lower_missing = n - sum(has_lower), n_coverage = sum(valid_cov), n_covered = sum(cover, na.rm = TRUE),
          n_distance = sum(valid_dist), n_missing_lower_among_selected = sum(chosen & !has_lower)), id)
        if (method %in% methods[3:4]) {
          roots <- v$usable_roots[is.finite(v$usable_roots)]
          stopifnot(all(roots >= 0L & roots <= 500L), all(v$outer_draws[has_lower] == 500L),
                    all(v$usable_roots[has_lower] > 0L))
          diagnostics[[length(diagnostics) + 1L]] <- data.frame(gap, learner, target, method,
            finite_95_lower = sum(has_lower), attempted = n, roots_recorded = length(roots),
            min_roots = if (length(roots)) min(roots) else NA_integer_,
            max_roots = if (length(roots)) max(roots) else NA_integer_)
        }
      }
    }
  }
  d <- selections$DINA
  g <- selections$GRF
  stopifnot(identical(d$replicate_id, g$replicate_id))
  both <- d$n_selected > 0L & g$n_selected > 0L
  cat(sprintf("k=%+d paired=%d both_selected=%d different_memberships_when_both_selected=%d one_only_selected=%d neither_selected=%d\n",
    gap, nrow(d), sum(both), sum(both & d$n_selected != g$n_selected),
    sum(xor(d$n_selected > 0L, g$n_selected > 0L)), sum(d$n_selected == 0L & g$n_selected == 0L)))
  first_differences <- head(which(d$n_selected != g$n_selected), 10L)
  if (length(first_differences))
    print(data.frame(k = gap, replicate_id = d$replicate_id[first_differences],
                     DINA = d$selection[first_differences], n_DINA = d$n_selected[first_differences],
                     GRF = g$selection[first_differences], n_GRF = g$n_selected[first_differences]),
          row.names = FALSE)
}

reason_key <- function(x) with(x, paste(key(k, learner, target, metric, method), reason, sep = "|"))
if (length(expected_reasons)) {
  expected <- do.call(rbind, expected_reasons)
  observed <- reason_key(nonreturns)
  keys <- reason_key(expected)
  stopifnot(!anyDuplicated(keys), !anyDuplicated(observed), setequal(observed, keys),
            all(nonreturns$n[match(keys, observed)] == expected$n))
} else stopifnot(!nrow(nonreturns))

# Independently parse each Markdown fragment and compare its 42 numeric cells
# against the verified summaries, with the manuscript's rounding conventions.
labels <- c("Biomarker positive ($g_1$, $n=60$)", "Age $\\leq 65$ ($g_2$, $n=100$)",
            "Other selected subgroup", "Mean selected size", "Unadjusted", "MR", methods, methods)
quantities <- c(rep("selection_probability", 3L), "mean_selected_size", rep("bias", 2L),
                rep("lower_coverage", 4L), rep("lower_distance", 4L))
which_method <- c("g1", "g2", "other", "selected", "Unadjusted", "MR", methods, methods)
for (learner in learners) {
  lines <- readLines(file.path(directory, paste0("table_", tolower(learner), ".qmd")), encoding = "UTF-8")
  stopifnot("| Quantity | $k=-1$ | $k=0$ | $k=+1$ |" %in% lines,
            identical(sub("^\\| \\*(.*?)\\* .*", "\\1", grep("^\\| \\*", lines, value = TRUE)),
              c("Selection probability (%)", "Bias", "Lower-bound coverage (%)", "Mean distance below unadjusted estimate")))
  body <- grep("^\\| [^*]", lines, value = TRUE)
  body <- body[!startsWith(body, "| Quantity ")]
  stopifnot(length(body) == length(labels))
  for (i in seq_along(labels)) {
    fields <- trimws(strsplit(body[i], "|", fixed = TRUE)[[1L]])[-1L]
    stopifnot(length(fields) == 4L, fields[1L] == labels[i])
    ids <- key(-1:1, learner, "selected", quantities[i], which_method[i])
    values <- s$estimate[match(ids, s_key)]
    display <- fields[-1L]
    stopifnot(all((display == "—") == !is.finite(values)))
    use <- is.finite(values)
    decimal <- quantities[i] %in% c("selection_probability", "mean_selected_size", "lower_coverage")
    if (decimal) {
      stopifnot(all(display[use] == sprintf("%.1f", values[use])))
    } else {
      # Numerically compare two significant digits; trailing zeros have no effect on value.
      stopifnot(all(as.numeric(display[use]) == as.numeric(sprintf("%.2g", values[use]))))
    }
  }
}
print(do.call(rbind, diagnostics), row.names = FALSE, width = 160L)
cat(sprintf("PASS: %d complete paired trials, %d native result rows, 144 summary rows (including MCSEs), 48 availability rows, %d reason counts and both table fragments (84 numeric cells).\n",
            nrow(trial) / 16L, nrow(trial), nrow(nonreturns)))
