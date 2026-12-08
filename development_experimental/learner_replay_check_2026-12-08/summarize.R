# Outcome tables for REPORT_fs_learner_replay_check_v01.md, from results/*_summary.csv.
# Usage, from the repository root:
#   Rscript development_experimental/learner_replay_check_2026-12-08/summarize.R
HERE <- "development_experimental/learner_replay_check_2026-12-08"
OUT <- file.path(HERE, "results")
rd <- function(case) read.csv(file.path(OUT, paste0(case, "_summary.csv")), stringsAsFactors = FALSE)
x <- do.call(rbind, lapply(c("L1", "L2", "L3"), function(cs) {
  d <- rd(cs)
  cols <- c("case", "analysis", "learner", "status", "native_identified", "native_n_selected",
            "replay_family", "replay_family_unique", "native_evaluated", "A_extras_in_replay",
            "A_missing_from_replay", "A_order_identical", "A_max_abs_beta_diff",
            "B_replay_winner_matches_native", "B_literal_native_zero_matches_native",
            "B_admitted_replay", "B_admitted_native", "B_admitted_sets_equal", "C_states",
            "C_disagreements", "C_replay_none", "C_native_none", "C_replay_distinct_winners",
            "D_replay_winners", "D_outside_native_set", "replay_full_cohort",
            "C_replay_winner_full_cohort", "replay_has_appended_H", "replay_nonfinite_beta",
            "seconds")
  for (c in setdiff(cols, names(d))) d[[c]] <- NA
  d[cols]
}))
x$stratum <- ifelse(x$case == "L2", paste0("L2 ", sub("_.*", "", x$analysis)), x$case)
utils::write.csv(x, file.path(OUT, "all_analyses.csv"), row.names = FALSE)

lg <- function(v) as.logical(v)
tab_for <- function(learner) {
  d <- x[x$learner == learner, ]
  do.call(rbind, lapply(split(d, factor(d$stratum, levels = unique(d$stratum))), function(s) {
    ok <- s$status == "checked"
    data.frame(
      case = s$stratum[1], analyses = nrow(s), errors = sum(grepl("^error", s$status)),
      identified = sum(lg(s$native_identified) %in% TRUE), checked = sum(ok),
      `A extras` = sum(s$A_extras_in_replay[ok]), `A missing` = sum(s$A_missing_from_replay[ok]),
      `A order identical` = sprintf("%d/%d", sum(lg(s$A_order_identical[ok])), sum(ok)),
      `A max abs beta diff` = if (any(ok)) max(s$A_max_abs_beta_diff[ok]) else NA,
      `B winner` = sprintf("%d/%d", sum(lg(s$B_replay_winner_matches_native[ok])), sum(ok)),
      `B literal zero` = sprintf("%d/%d", sum(lg(s$B_literal_native_zero_matches_native[ok])), sum(ok)),
      `B admitted equal` = sprintf("%d/%d", sum(lg(s$B_admitted_sets_equal[ok])), sum(ok)),
      `C states` = sum(s$C_states[ok]), `C disagreements` = sum(s$C_disagreements[ok]),
      `C no-selection (replay/native)` = sprintf("%d/%d", sum(s$C_replay_none[ok]), sum(s$C_native_none[ok])),
      `D winners` = sum(s$D_replay_winners[ok]), `D outside native set` = sum(s$D_outside_native_set[ok]),
      check.names = FALSE, stringsAsFactors = FALSE)
  }))
}
md <- function(df) {
  h <- paste0("| ", paste(names(df), collapse = " | "), " |")
  s <- paste0("|", paste(rep(":--", ncol(df)), collapse = "|"), "|")
  b <- apply(df, 1, function(r) paste0("| ", paste(trimws(format(r)), collapse = " | "), " |"))
  c(h, s, b)
}
lines <- c()
for (lr in c("DINA", "GRF")) {
  t <- tab_for(lr)
  tot <- t[1, ]; tot$case <- "**total**"
  for (c in names(t)[-1]) {
    v <- t[[c]]
    tot[[c]] <- if (is.numeric(v)) (if (grepl("max abs", c)) max(v, na.rm = TRUE) else sum(v)) else {
      p <- strsplit(v, "/"); sprintf("%d/%d", sum(as.integer(sapply(p, `[`, 1))), sum(as.integer(sapply(p, `[`, 2))))
    }
  }
  lines <- c(lines, "", paste0("### ", lr), "", md(rbind(t, tot)))
}
writeLines(lines, file.path(OUT, "outcome_tables.md"))
cat(lines, sep = "\n")
# Per-analysis detail
det <- x[, c("stratum", "analysis", "native_n_selected", "replay_family", "replay_family_unique",
             "native_evaluated", "B_admitted_native", "C_replay_distinct_winners", "C_replay_none",
             "replay_full_cohort", "C_replay_winner_full_cohort", "C_disagreements", "seconds")]
writeLines(md(det), file.path(OUT, "per_analysis.md"))
