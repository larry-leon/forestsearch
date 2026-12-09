# Block B: simulated trials across designs. Usage:
#   Rscript .../blockB.R <cap-epoch> [workers]
# Pools h10 / h15 (fs-post-selection pool files, read only); n 250 / 500 / 1000;
# censoring cens_adjust = log(1.5) (baseline) and log(0.55) (about half the
# baseline events; results/B/censoring_pilot.csv); thresholds 1 / 1 and
# 0.90 / 0.80. Trial IDs 50001.. (h10), 60001.. (h15); data seed 2026120700 + id;
# banks seed 1026120700 + id (5,000 / 1,000 / 500); K3 states 1,000 from
# L'Ecuyer seed 2026620700 + id (as V3). In the n = 500, 0.90 / 0.80 cells a
# second analysis per trial uses m1.threshold = median of the trial's replay
# family's treated-arm medians (finite m1 values; taken from a family-stage run).
# Sizing rule: the first 10 trials of every cell first; if the projected total
# for Block B exceeds 3.5 hours, 50 trials per cell instead of 100.
source("development_experimental/forest_ci_stress_2026-12-08/common.R")
argv <- commandArgs(trailingOnly = TRUE)
DEADLINE <- as.POSIXct(as.numeric(argv[1]), origin = "1970-01-01")
WORKERS <- if (length(argv) > 1) as.integer(argv[2]) else 60L
OUT <- file.path(HERE, "results", "B"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
NS <- 1000L
CENS <- c(base = log(1.5), heavy = log(0.55))
DGMS <- list(h10 = read_dgm("h10"), h15 = read_dgm("h15"))
THR <- list("1/1" = c(1, 1), "0.90/0.80" = c(0.90, 0.80))

make_task <- function(pool, n, cens, thr, k, m1 = FALSE) {
  id <- (if (pool == "h10") 50000L else 60000L) + k
  key <- sprintf("B_%s_n%d_%s_%s_%d%s", pool, n, cens, gsub("[/.]", "", thr), id, if (m1) "_m1" else "")
  meta <- list(pool = pool, n = n, cens = cens, thresholds = thr, id = id, trial_index = k, m1_extra = m1)
  list(key = key, meta = meta, fun = function() {
    tv <- THR[[thr]]
    cs <- trial_case(DGMS[[pool]], id, tv[1], tv[2], n = n, cens = CENS[[cens]])
    extra <- list()
    if (m1) {
      s <- suppressMessages(suppressWarnings(stage_only(cs)))
      P <- if (s$identified) s$P else if (!is.null(s$res$calibration$selector)) environment(s$res$calibration$selector)$P else NULL
      m1v <- if (is.null(P)) numeric() else P$m1[!is.na(P$m1)]
      if (!length(m1v)) {
        return(list(row = data.frame(key = key, error_kind = NA_character_, skipped = "no family m1 values",
                                     stringsAsFactors = FALSE), intervals = NULL))
      }
      cs$settings$m1.threshold <- stats::median(m1v)
      extra$m1_threshold <- cs$settings$m1.threshold
    }
    a <- analyze(cs, key, NS, 2026620700L + id)
    for (nm in names(extra)) a$row[[nm]] <- extra[[nm]]
    a$row$events <- sum(cs$df$event_sim)
    a
  })
}
cells <- expand.grid(pool = c("h10", "h15"), n = c(250L, 500L, 1000L), cens = names(CENS), thr = names(THR),
                     stringsAsFactors = FALSE)
stopifnot(nrow(cells) == 24L)
tasks_for <- function(ks) {
  out <- list()
  for (i in seq_len(nrow(cells))) {
    c1 <- cells[i, ]
    for (k in ks) {
      out[[length(out) + 1L]] <- make_task(c1$pool, c1$n, c1$cens, c1$thr, k)
      if (c1$n == 500L && c1$thr == "0.90/0.80") out[[length(out) + 1L]] <- make_task(c1$pool, c1$n, c1$cens, c1$thr, k, m1 = TRUE)
    }
  }
  out
}

t0 <- Sys.time()
sizing_file <- file.path(OUT, "B_sizing.txt")
# Phase 1: first 10 trials of every cell.
p1 <- tasks_for(1:10)
if (!file.exists(file.path(OUT, "phase1_done"))) {
  t1 <- Sys.time()
  run_tasks("B", p1, WORKERS, DEADLINE, planned = 2600L)
  el1 <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
  rows <- collect("B")$rows
  rows$cellkey <- paste(rows$pool, rows$n, rows$cens, rows$thresholds, rows$m1_extra)
  per <- rows[, .(mean_secs = mean(secs_total, na.rm = TRUE), n = .N), by = cellkey]
  rem_secs_100 <- sum(per$mean_secs * 90)
  rem_secs_50 <- sum(per$mean_secs * 40)
  proj100 <- (el1 + rem_secs_100 / WORKERS) / 3600
  proj50 <- (el1 + rem_secs_50 / WORKERS) / 3600
  trials <- if (proj100 > 3.5) 50L else 100L
  writeLines(c(sprintf("phase 1 (first 10 trials per cell, %d analyses): %.1f min wall-clock with %d workers", length(p1), el1 / 60, WORKERS),
               sprintf("summed per-analysis seconds in phase 1: %.0f", sum(rows$secs_total, na.rm = TRUE)),
               sprintf("projected Block B total at 100 trials per cell: %.2f h", proj100),
               sprintf("projected Block B total at 50 trials per cell: %.2f h", proj50),
               sprintf("sizing rule (> 3.5 h -> 50 per cell): %d trials per cell", trials)), sizing_file)
  utils::write.csv(per, file.path(OUT, "B_phase1_cell_seconds.csv"), row.names = FALSE)
  writeLines(as.character(trials), file.path(OUT, "phase1_done"))
}
trials <- as.integer(readLines(file.path(OUT, "phase1_done")))
cat(readLines(sizing_file), sep = "\n")
p2 <- tasks_for(11:trials)
planned <- length(tasks_for(1:trials))
run_tasks("B", p2, WORKERS, DEADLINE, planned = planned)
cl <- collect("B")
utils::write.csv(cl$rows, file.path(OUT, "B_analyses.csv"), row.names = FALSE)
utils::write.csv(cl$intervals, file.path(OUT, "B_intervals.csv"), row.names = FALSE)
cat(sprintf("Block B wall-clock this run: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))),
    file = file.path(OUT, "B_timing.txt"), append = TRUE)
