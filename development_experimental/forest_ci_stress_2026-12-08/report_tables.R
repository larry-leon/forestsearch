# Compact markdown tables for the report, from the summarize.R outputs and
# the per-analysis CSVs. Usage: Rscript .../report_tables.R
suppressPackageStartupMessages(library(data.table))
HERE <- "/home/larryleon/Documents/GitHub/forestsearch/development_experimental/forest_ci_stress_2026-12-08"
R <- function(...) file.path(HERE, "results", ...)
md <- function(d) {
  d <- as.data.frame(d)
  c(paste0("| ", paste(names(d), collapse = " | "), " |"),
    paste0("|", paste(rep(":--", ncol(d)), collapse = "|"), "|"),
    apply(d, 1, function(x) paste0("| ", paste(trimws(x), collapse = " | "), " |")))
}
fmt <- function(s, by) {
  s[, .(by = do.call(paste, c(.SD[, by, with = FALSE], sep = " / ")),
        analyses, refusals, errors, identified = sprintf("%d (%.0f%%)", identified, 100 * identified / pmax(1, analyses - refusals - errors)),
        family, `K4 12/12` = sprintf("%d / %d", k4_all12, calibrated), `K4 fail` = k4_fail, `K5 fail` = k5_fail,
        `literal disagree (zero; states)` = sprintf("%d; %d of %s", zero_disagree, states_disagree, format(states, big.mark = ",", scientific = FALSE)),
        `dup acted (zero; states)` = sprintf("%d; %s", dup_acted_zero, format(states_dup_acted, big.mark = ",")),
        `dup changed winner` = dup_changed_zero + states_dup_changed,
        `gate / re-filter changed` = sprintf("%d / %d", gate_changed, refilter_changed),
        `N<10 acted` = nlt10_acted, findings)]
}
out <- character()
if (file.exists(R("A", "A_summary_overall.csv"))) {
  out <- c(out, "### Block A by setting", "")
  for (f in c("group", "nmin", "d0min", "hrthreshold", "pair", "maxk")) {
    s <- fread(R("A", sprintf("A_summary_%s.csv", f)))
    byc <- names(s)[1]
    t <- fmt(s, byc); setnames(t, "by", byc)
    out <- c(out, sprintf("By %s%s:", byc, if (f != "group") " (480-configuration grid)" else ""), "", md(t), "")
  }
}
if (file.exists(R("B", "B_summary_cell.csv"))) {
  s <- fread(R("B", "B_summary_cell.csv"))
  s[, m1 := ifelse(m1_extra %in% TRUE, "m1", "-")]
  setorder(s, pool, n, cens, thresholds, m1)
  t <- fmt(s, c("pool", "n", "cens", "thresholds", "m1"))
  setnames(t, "by", "pool / n / censoring / thresholds / m1")
  out <- c(out, "### Block B by cell", "", md(t), "")
  a <- fread(R("B", "B_analyses.csv"))
  tm <- a[is.na(error_kind) | error_kind == "", .(analyses = .N,
          `identified: median s (IQR)` = sprintf("%.0f (%.0f-%.0f)", median(secs_total[identified]), quantile(secs_total[identified], .25), quantile(secs_total[identified], .75)),
          `not identified: median s` = sprintf("%.0f", median(secs_total[!identified])),
          `K3 literal, identified: median s` = sprintf("%.1f", median(k3_secs_literal[identified], na.rm = TRUE)),
          `native search: median s` = sprintf("%.1f", 60 * median(search_minutes, na.rm = TRUE))), by = .(n)][order(n)]
  out <- c(out, "### Timings per call by trial size (Block B, 54 concurrent analyses)", "", md(tm), "")
}
if (file.exists(R("C", "C_summary_cell.csv"))) {
  s <- fread(R("C", "C_summary_cell.csv"))
  t <- fmt(s, c("pool", "thresholds")); setnames(t, "by", "pool / thresholds")
  t[, c("K4 12/12", "K4 fail", "K5 fail") := NULL]
  out <- c(out, "### Block C by cell", "", md(t), "")
}
writeLines(out, R("report_tables.md"))
cat(out, sep = "\n")
