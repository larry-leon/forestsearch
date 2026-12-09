# Block C: large agreement run, family and assertion stage only (no
# calibration). h10 / h15 at n = 500, baseline censoring, thresholds 1 / 1 and
# 0.90 / 0.80, 1,250 trials per cell: IDs 70001-71250 (h10), 80001-81250 (h15).
# K1-K3 with the literal pipeline at zero and at 1,000 perturbed states
# (L'Ecuyer seed 2026620700 + id). Usage: Rscript .../blockC.R <cap-epoch> [workers]
source("development_experimental/forest_ci_stress_2026-12-08/common.R")
argv <- commandArgs(trailingOnly = TRUE)
DEADLINE <- as.POSIXct(as.numeric(argv[1]), origin = "1970-01-01")
WORKERS <- if (length(argv) > 1) as.integer(argv[2]) else 60L
OUT <- file.path(HERE, "results", "C"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
DGMS <- list(h10 = read_dgm("h10"), h15 = read_dgm("h15"))
THR <- list("1/1" = c(1, 1), "0.90/0.80" = c(0.90, 0.80))
tasks <- list()
# Interleave cells so that a deadline stop leaves every cell partly covered.
for (k in 1:1250) for (pool in c("h10", "h15")) for (thr in names(THR)) {
  id <- (if (pool == "h10") 70000L else 80000L) + k
  key <- sprintf("C_%s_%s_%d", pool, gsub("[/.]", "", thr), id)
  local({
    pool <- pool; thr <- thr; id <- id; key <- key
    tasks[[length(tasks) + 1L]] <<- list(key = key, meta = list(pool = pool, thresholds = thr, id = id),
      fun = function() {
        tv <- THR[[thr]]
        analyze(trial_case(DGMS[[pool]], id, tv[1], tv[2]), key, 1000L, 2026620700L + id, full = FALSE)
      })
  })
}
stopifnot(length(tasks) == 5000L)
t0 <- Sys.time()
run_tasks("C", tasks, WORKERS, DEADLINE)
cl <- collect("C")
utils::write.csv(cl$rows, file.path(OUT, "C_analyses.csv"), row.names = FALSE)
cat(sprintf("Block C wall-clock this run: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))),
    file = file.path(OUT, "C_timing.txt"), append = TRUE)
