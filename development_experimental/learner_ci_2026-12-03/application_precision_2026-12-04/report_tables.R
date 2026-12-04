# Materialize tables from completed records before rendering the QMD. From the
# repository root: Rscript <study>/report_tables.R <study>/results [section]
# Sections are all, final, precision, observed, and parents. Output is Markdown.
args <- commandArgs(trailingOnly = TRUE)
study <- "development_experimental/learner_ci_2026-12-03/application_precision_2026-12-04"
results <- if (length(args)) args[1L] else file.path(study, "results")
section <- if (length(args) >= 2L) args[2L] else "all"
stopifnot(length(args) <= 2L, section %in% c("all", "final", "precision", "observed", "parents"))
read_result <- function(name) {
  read.csv(file.path(results, paste0(name, ".csv")), stringsAsFactors = FALSE)
}
precision <- read_result("precision")
final <- read_result("final_intervals")
chains <- read_result("chains")
chains <- chains[chains$rep %in% seq_len(8L), ]
parents <- read_result("parent_counts")
methods <- c("Naive unadjusted" = "Unadjusted", "Original normal MR-IJ" = "MR-IJ normal",
             calibrated_ordinary = "Calibrated ordinary", calibrated_ij = "Calibrated IJ")
method_name <- function(x) ifelse(x %in% names(methods), methods[x], x)
target_name <- function(x) ifelse(x == "selected", "Subgroup", "Complement")
sorting <- function(x) {
  ids <- unique(c(names(methods), x$method))
  x[order(x$fit, match(x$target, c("selected", "complement")), x$rung, match(x$method, ids)), ]
}
precision <- sorting(precision)
final <- sorting(final)
fits <- unique(precision$fit)
targets <- c("selected", "complement")
get_group <- function(x, fit, target, rung = NULL) {
  keep <- x$fit == fit & x$target == target
  if (!is.null(rung)) keep <- keep & x$rung == rung
  x[keep, , drop = FALSE]
}

# Reconstruct the displayed variability and signed paired changes independently
# from the individual bounds. Each distinct cell must contain all eight chains.
close <- function(a, b) {
  identical(is.finite(a), is.finite(b)) && all(abs(a[is.finite(a)] - b[is.finite(b)]) < 1e-10)
}
for (i in seq_len(nrow(precision))) {
  row <- precision[i, ]
  x <- get_group(chains, row$fit, row$target, row$rung)
  x <- x[x$method == row$method, ]
  endpoints <- x$lower_95[is.finite(x$lower_95)]
  stopifnot(setequal(x$rep, seq_len(8L)), !anyDuplicated(x$rep), row$attempted == 8L,
            row$available == length(endpoints), close(row$endpoint_sd, sd(endpoints)))
  if (length(endpoints)) stopifnot(close(row$endpoint_min, min(endpoints)),
                                   close(row$endpoint_max, max(endpoints)),
                                   close(row$endpoint_mean, mean(endpoints)))
  if (!is.na(row$previous) && nzchar(row$previous)) {
    prev <- get_group(chains, row$fit, row$target, row$previous)
    prev <- prev[prev$method == row$method, ]
    delta <- x$lower_95 - prev$lower_95[match(x$rep, prev$rep)]
    delta <- delta[is.finite(delta)]
    stopifnot(row$paired_n == length(delta), close(row$change, mean(delta)),
              close(row$paired_se, sd(delta) / sqrt(length(delta))))
    if (length(endpoints) == 8L && length(delta) == 8L && is.finite(row$ordinary_se) &&
        row$ordinary_se > 0) {
      tolerance <- 0.05 * row$ordinary_se
      decision <- if (sd(endpoints) <= tolerance && abs(mean(delta)) <= tolerance) "met" else "above target"
      stopifnot(row$status == decision)
    }
  }
}

fmt <- function(x) {
  vapply(x, function(v) if (is.finite(v)) format(signif(v, 3), trim = TRUE,
                                                  scientific = FALSE) else "—", character(1))
}
span <- function(lo, hi) {
  a <- fmt(lo)
  b <- fmt(hi)
  ifelse(is.finite(lo) & is.finite(hi), ifelse(a == b, a, paste(a, b, sep = " to ")), "—")
}
range_text <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) span(min(x), max(x)) else "—"
}
count_range <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return("—")
  if (min(x) == max(x)) as.character(min(x)) else paste(min(x), max(x), sep = "–")
}
counts <- function(x) {
  x <- x[x > 0]
  if (!length(x)) return("—")
  paste(paste(names(x), as.integer(x)), collapse = ", ")
}
md <- function(...) cat(..., "\n\n", sep = "")
md_table <- function(headers, data) {
  stopifnot(ncol(data) == length(headers))
  line <- function(x) {
    x <- ifelse(is.na(x), "—", gsub("|", "\\|", as.character(x), fixed = TRUE))
    cat("| ", paste(x, collapse = " | "), " |\n", sep = "")
  }
  line(headers)
  line(rep("---", length(headers)))
  for (i in seq_len(nrow(data))) line(unlist(data[i, , drop = FALSE], use.names = FALSE))
  cat("\n")
}

if (section %in% c("all", "final")) {
  md("## Independent reporting chains")
  md("Each endpoint uses one fresh chain at the selected rung. The two limits in brackets form the two-sided 95% interval. All estimates and limits use the fitted mean-difference scale.")
  for (fit in fits) {
    x <- final[final$fit == fit, ]
    stopifnot(length(unique(x$rung)) == 1L)
    md("### ", toupper(fit), ", rung ", unique(x$rung))
    intervals <- ifelse(is.finite(x$lower_95_two_sided) & is.finite(x$upper_95_two_sided),
      paste0("[", fmt(x$lower_95_two_sided), ", ", fmt(x$upper_95_two_sided), "]"), "—")
    roots <- ifelse(is.finite(x$usable_roots) & is.finite(x$outer_draws),
                    paste0(x$usable_roots, "/", x$outer_draws), "—")
    s <- precision[precision$fit == fit & precision$rung == unique(x$rung), ]
    key <- function(d) paste(d$target, d$method)
    idx <- match(key(x), key(s))
    stopifnot(!anyNA(idx))
    status <- if ("precision_status" %in% names(x)) x$precision_status else s$status[idx]
    rows <- data.frame(target_name(x$target), method_name(x$method), fmt(x$estimate),
                       fmt(x$lower_95), intervals, roots, status)
    md_table(c("Target", "Method", "Center", "Lower 95%", "Two-sided 95%", "Roots", "Precision"), rows)
    for (i in which(!is.finite(x$lower_95))) {
      reason <- if (is.na(x$reason[i]) || !nzchar(x$reason[i])) "No reason was stored." else x$reason[i]
      md(target_name(x$target[i]), ", ", method_name(x$method[i]), ". ", reason)
    }
  }
}

if (section %in% c("all", "precision")) {
  md("## Repeatability of one-sided lower bounds")
  md("The range and SD refer to individual complete-chain endpoints. The percentage in parentheses after the SD uses the target's fixed fitted ordinary SE as the denominator. Change is the signed mean of paired differences from the previous rung, followed by its paired SE. Available counts use the one-sided lower endpoint.")
  for (fit in fits) for (target in targets) {
    x <- get_group(precision, fit, target)
    scale <- unique(x$ordinary_se)
    stopifnot(length(scale) == 1L)
    md("### ", toupper(fit), " ", tolower(target_name(target)), ", ordinary SE ", fmt(scale))
    variability <- ifelse(is.finite(x$sd_ratio),
      paste0(fmt(x$endpoint_sd), " (", fmt(100 * x$sd_ratio), "%)"), fmt(x$endpoint_sd))
    change <- ifelse(is.finite(x$change), paste0(fmt(x$change), " (", fmt(x$paired_se), ")"), "—")
    partial <- which(is.finite(x$change) & !is.na(x$paired_n) & x$paired_n != x$attempted)
    change[partial] <- paste0(change[partial], ", pairs ", x$paired_n[partial])
    rows <- data.frame(x$rung, method_name(x$method), paste(x$available, x$attempted, sep = "/"),
                       span(x$endpoint_min, x$endpoint_max), variability, change, x$status)
    md_table(c("Rung", "Method", "Available", "Lower range", "SD (% SE)", "Change (SE)", "Precision"), rows)
    missing <- get_group(chains, fit, target)
    missing <- missing[!is.finite(missing$lower_95), ]
    if (nrow(missing)) {
      missing$reason[is.na(missing$reason) | !nzchar(missing$reason)] <- "No reason was stored."
      why <- aggregate(rep(1L, nrow(missing)), missing[c("rung", "method", "reason")], sum)
      md_table(c("Rung", "Unavailable method", "Reason", "Chains"),
               data.frame(why$rung, method_name(why$method), why$reason, why$x))
    }
  }
}

if (section %in% c("all", "observed")) {
  md("## Observed MR and IJ diagnostics")
  md("Each range spans the eight diagnostic chains. The selected and fixed correction terms are subtracted from the unadjusted estimate. Each reporting row gives the single fresh chain. The native IJ source labels ij, ij_raw and wald_fallback denote corrected variance, raw variance and the fitted ordinary scale, respectively.")
  for (fit in fits) {
    md("### ", toupper(fit))
    rows <- list()
    for (target in targets) {
      diag <- get_group(chains, fit, target)
      diag <- diag[diag$method == "calibrated_ordinary", ]
      report <- get_group(final, fit, target)
      report <- report[report$method == "calibrated_ordinary", ]
      slices <- c(split(diag, diag$rung), list(reporting = report))
      for (label in names(slices)) {
        z <- slices[[label]]
        src <- ifelse(is.na(z$observed_ij_source), "unavailable", z$observed_ij_source)
        rows[[length(rows) + 1L]] <- data.frame(target_name(target), label,
          count_range(z$observed_usable), range_text(z$selection_bias), range_text(z$fixed_bias),
          range_text(z$observed_ij_se), counts(table(src)))
      }
    }
    md_table(c("Target", "Chain set", "Usable observed", "Selected term", "Fixed term",
               "IJ scale", "IJ sources"), do.call(rbind, rows))
  }
}

if (section %in% c("all", "parents")) {
  md("## Calibration-parent diagnostics")
  md("The root range spans chains. Inner counts span parents with a recorded count, using one shared inner bank per chain. Missing-root reasons and IJ sources sum over parents within the indicated chains. “Both” denotes matching diagnostic summaries for calibrated ordinary and calibrated IJ. The reporting row uses the independent chain.")
  for (fit in fits) for (target in targets) {
    md("### ", toupper(fit), " ", tolower(target_name(target)))
    diag <- get_group(chains, fit, target)
    report <- get_group(final, fit, target)
    groups <- c(split(diag, diag$rung), list(reporting = report))
    rows <- list()
    for (label in names(groups)) for (method in c("calibrated_ordinary", "calibrated_ij")) {
      d <- groups[[label]]
      d <- d[d$method == method, ]
      p <- get_group(parents, fit, target, unique(d$rung))
      p <- p[p$method == method & p$rep %in% (if (label == "reporting") 9L else seq_len(8L)), ]
      if (isTRUE(all(is.finite(d$usable_roots)))) {
        stopifnot(sum(p$Freq[p$root_status == "finite root"]) == sum(d$usable_roots),
                  sum(p$Freq) == sum(d$outer_draws))
      }
      miss <- p[p$root_status != "finite root", ]
      reasons <- if (nrow(miss)) counts(tapply(miss$Freq, miss$root_status, sum)) else "0"
      src <- if (nrow(p)) counts(tapply(p$Freq, p$parent_ij_source, sum)) else "—"
      row <- data.frame(chain_set = label, method = method_name(method),
          roots = count_range(d$usable_roots), inner = count_range(c(d$inner_min, d$inner_max)),
          reasons = reasons, sources = src)
      if (method == "calibrated_ij" && identical(row[-2L], rows[[length(rows)]][-2L])) {
        rows[[length(rows)]]$method <- "Both"
      } else {
        rows[[length(rows) + 1L]] <- row
      }
    }
    md_table(c("Chain set", "Method", "Usable roots", "Usable inner", "Missing roots", "Parent IJ sources"),
             do.call(rbind, rows))
  }
}
