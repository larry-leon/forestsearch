# Summary tables for the stress test (reads results/<block>/rows/*.rds).
# Usage: Rscript .../summarize.R [blocks...]   (default A B C)
suppressPackageStartupMessages(library(data.table))
HERE <- "/home/larryleon/Documents/GitHub/forestsearch/development_experimental/forest_ci_stress_2026-12-08"
argv <- commandArgs(trailingOnly = TRUE)
BLOCKS <- if (length(argv)) argv else c("A", "B", "C")
collect <- function(block) {
  fs <- list.files(file.path(HERE, "results", block, "rows"), pattern = "\\.rds$", full.names = TRUE)
  xs <- lapply(fs, readRDS)
  list(rows = rbindlist(lapply(xs, `[[`, "row"), fill = TRUE),
       intervals = rbindlist(lapply(xs, `[[`, "intervals"), fill = TRUE))
}
num <- function(x) suppressWarnings(as.numeric(x))
lg <- function(x) x %in% c(TRUE, "TRUE")
mm <- function(x) { x <- num(x); x <- x[is.finite(x)]; if (!length(x)) "-" else sprintf("%g (%g-%g)", median(x), min(x), max(x)) }
smry <- function(r, by) {
  r[, {
    idf <- lg(identified)
    st <- num(k3_states); st[is.na(st)] <- 0
    .(analyses = .N,
      errors = sum(!is.na(error_kind) & !(error_kind %in% c("refusal", "native_refusal"))),
      refusals = sum(error_kind %in% c("refusal", "native_refusal")),
      identified = sum(idf), ident_rate = round(mean(idf[is.na(error_kind)]), 3),
      family = mm(family),
      calibrated = if ("calibrated" %in% names(.SD)) sum(lg(calibrated)) else NA_integer_,
      k4_all12 = if ("rows_available" %in% names(.SD)) sum(lg(calibrated) & num(rows_available) == 12, na.rm = TRUE) else NA_integer_,
      k4_fail = if ("k4_ok" %in% names(.SD)) sum(k4_ok %in% c(FALSE, "FALSE")) else NA_integer_,
      k5_fail = if ("k5_ok" %in% names(.SD)) sum(k5_ok %in% c(FALSE, "FALSE")) else NA_integer_,
      zero_disagree = sum(k3_zero_agree %in% c(FALSE, "FALSE")),
      states = sum(st), states_disagree = sum(num(k3_states_disagree), na.rm = TRUE),
      dup_acted_zero = sum(lg(k3_zero_dup_acted)), dup_changed_zero = sum(lg(k3_zero_dup_changed)),
      states_dup_acted = sum(num(k3_states_dup_acted), na.rm = TRUE),
      states_dup_changed = sum(num(k3_states_dup_changed), na.rm = TRUE),
      gate_changed = sum(num(k3_states_gate_changed), na.rm = TRUE) + sum(lg(k3_zero_gate_changed)),
      refilter_changed = sum(num(k3_states_refilter_changed), na.rm = TRUE) + sum(lg(k3_zero_refilter_changed)),
      nlt10_acted = sum(num(k3_states_nlt10_acted), na.rm = TRUE) + sum(num(nlt10_removed_zero) > 0, na.rm = TRUE),
      findings = sum(!is.na(finding)),
      secs_median = round(median(num(secs_total), na.rm = TRUE), 1),
      secs_ident_median = round(median(num(secs_total)[idf], na.rm = TRUE), 1),
      secs_noid_median = round(median(num(secs_total)[!idf & is.na(error_kind)], na.rm = TRUE), 1))
  }, by = by]
}
md <- function(d) {
  d <- as.data.frame(d)
  h <- paste0("| ", paste(names(d), collapse = " | "), " |")
  s <- paste0("|", paste(rep(":--", ncol(d)), collapse = "|"), "|")
  b <- apply(d, 1, function(x) paste0("| ", paste(x, collapse = " | "), " |"))
  c(h, s, b)
}
out_md <- character()
for (B in BLOCKS) {
  cl <- collect(B)
  r <- cl$rows
  if (!nrow(r)) next
  for (cc in c("k3_zero_gate_changed", "k3_zero_refilter_changed", "k3_states_gate_changed", "k3_states_refilter_changed",
               "k3_states_nlt10_acted", "nlt10_removed_zero", "k3_zero_dup_changed", "calibrated", "k4_ok", "k5_ok",
               "rows_available", "finding", "k3_zero_agree", "k3_states", "k3_states_disagree", "k3_zero_dup_acted",
               "k3_states_dup_acted", "k3_states_dup_changed", "identified", "family", "error_kind"))
    if (!cc %in% names(r)) r[, (cc) := NA]
  fwrite(r, file.path(HERE, "results", B, paste0(B, "_analyses.csv")))
  if (nrow(cl$intervals)) fwrite(cl$intervals, file.path(HERE, "results", B, paste0(B, "_intervals.csv")))
  tabs <- list()
  if (B == "A") {
    r[, c("n.min", "d0.min", "hr.threshold", "pair", "maxk") := {
      s <- settings
      g <- function(k) sub(paste0(".*", k, "=([^;]*).*"), "\\1", ifelse(grepl(paste0(k, "="), s), s, NA))
      list(g("n.min"), g("d0.min"), g("hr.threshold"),
           ifelse(group == "grid", paste0(g("hr.consistency"), "/", g("pconsistency.threshold")), NA), g("maxk"))
    }]
    tabs$overall <- smry(r, NULL)
    tabs$group <- smry(r, "group")
    for (f in c("n.min", "d0.min", "hr.threshold", "pair", "maxk")) tabs[[f]] <- smry(r[group == "grid"], f)
    fwrite(smry(r, c("config", "group", "settings")), file.path(HERE, "results", "A", "A_per_config.csv"))
  } else if (B == "B") {
    r[, cell := paste(pool, paste0("n", n), cens, thresholds, ifelse(lg(m1_extra), "m1", ""))]
    tabs$cell <- smry(r, c("pool", "n", "cens", "thresholds", "m1_extra"))
    tabs$by_n <- smry(r, "n")
  } else if (B == "C") {
    tabs$cell <- smry(r, c("pool", "thresholds"))
  }
  for (nm in names(tabs)) fwrite(tabs[[nm]], file.path(HERE, "results", B, sprintf("%s_summary_%s.csv", B, gsub("[^A-Za-z0-9]", "", nm))))
  out_md <- c(out_md, sprintf("## Block %s (%d analyses)", B, nrow(r)), "")
  for (nm in names(tabs)) out_md <- c(out_md, sprintf("### by %s", nm), "", md(tabs[[nm]]), "")
  f <- r[!is.na(finding) | (!is.na(error_kind) & !(error_kind %in% c("refusal", "native_refusal")))]
  if (nrow(f)) {
    keep <- intersect(c("key", "settings", "pool", "n", "cens", "thresholds", "id", "error_kind", "finding", "error",
                        "unavailable_reasons", "k5_bad"), names(f))
    fwrite(f[, ..keep], file.path(HERE, "results", B, paste0(B, "_findings.csv")))
    out_md <- c(out_md, sprintf("### findings (%d analyses)", nrow(f)), "",
                md(f[, .N, by = .(kind = ifelse(is.na(finding), error_kind, finding), reason = substr(paste(error, unavailable_reasons), 1, 120))]), "")
  }
  nr <- r[error_kind %in% c("refusal", "native_refusal")]
  if (nrow(nr)) out_md <- c(out_md, "### refusals", "", md(nr[, .N, by = .(error_kind, msg = substr(error, 1, 100))]), "")
}
writeLines(out_md, file.path(HERE, "results", sprintf("tables_%s.md", paste(BLOCKS, collapse = ""))))
cat(out_md, sep = "\n")
