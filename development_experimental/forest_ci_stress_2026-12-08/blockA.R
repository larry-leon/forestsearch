# Block A: settings grid on the GBSG data (Table 4 forest preparation,
# stop_threshold = NULL). Usage: Rscript .../blockA.R <cap-epoch> [workers]
source("development_experimental/forest_ci_stress_2026-12-08/common.R")
argv <- commandArgs(trailingOnly = TRUE)
DEADLINE <- as.POSIXct(as.numeric(argv[1]), origin = "1970-01-01")
WORKERS <- if (length(argv) > 1) as.integer(argv[2]) else 60L
OUT <- file.path(HERE, "results", "A"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
NS <- 5000L

pairs <- list(c(1.00, 0.90), c(0.80, 0.90), c(1.00, 0.80), c(0.80, 0.70))
cfg <- list()
for (nmin in c(40, 50, 60, 70, 80)) for (dmin in c(5, 10, 15)) for (thr in c(0.80, 0.90, 1.00, 1.25))
  for (pp in pairs) for (mk in 1:2)
    cfg[[length(cfg) + 1L]] <- list(group = "grid", n.min = nmin, d0.min = dmin, d1.min = dmin, hr.threshold = thr,
                                    hr.consistency = pp[1], pconsistency.threshold = pp[2], maxk = mk)
stopifnot(length(cfg) == 480L)
for (pp in pairs) cfg[[length(cfg) + 1L]] <- list(group = "maxk3", maxk = 3, hr.consistency = pp[1], pconsistency.threshold = pp[2])
# m1.threshold percentiles of the Table 4 family's treated-arm medians (m1).
s0 <- stage_only(gbsg_case())
m1v <- s0$P$m1[!is.na(s0$P$m1)]
q <- stats::quantile(m1v, c(.25, .5, .75), names = FALSE, type = 7)
writeLines(c(sprintf("Table 4 family: %d candidates, %d with finite m1", s0$P$G, length(m1v)),
             sprintf("m1 percentiles 25/50/75: %s", paste(signif(q, 8), collapse = " / "))), file.path(OUT, "m1_percentiles.txt"))
for (i in 1:3) cfg[[length(cfg) + 1L]] <- list(group = paste0("m1_p", c(25, 50, 75)[i]), m1.threshold = q[i])
cfg[[length(cfg) + 1L]] <- list(group = "cuts20_table4", conf.cont_jcuts = list(er = 20, pgr = 20))
cfg[[length(cfg) + 1L]] <- list(group = "cuts20_0.90/0.80", conf.cont_jcuts = list(er = 20, pgr = 20), hr.threshold = 0.90, hr.consistency = 0.80)
stopifnot(length(cfg) == 489L)

lab <- function(x) paste(names(x), vapply(x, function(v) paste(unlist(v), collapse = ","), ""), sep = "=", collapse = ";")
tasks <- lapply(seq_along(cfg), function(i) {
  x <- cfg[[i]]
  over <- x[setdiff(names(x), "group")]
  key <- sprintf("A%03d", i)
  list(key = key, meta = list(config = i, group = x$group, settings = lab(over)),
       fun = function() {
         cs <- do.call(gbsg_case, over)
         analyze(cs, key, NS, 2026120900L + i)
       })
})
t0 <- Sys.time()
run_tasks("A", tasks, WORKERS, DEADLINE)
cl <- collect("A")
utils::write.csv(cl$rows, file.path(OUT, "A_analyses.csv"), row.names = FALSE)
utils::write.csv(cl$intervals, file.path(OUT, "A_intervals.csv"), row.names = FALSE)
cat(sprintf("Block A wall-clock this run: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))),
    file = file.path(OUT, "A_timing.txt"), append = TRUE)
