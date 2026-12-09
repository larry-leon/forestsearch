# Block E recheck for E6: which rows were unavailable. Evaluates blockE.R's
# helper and case definitions only (not its expected-behaviour write or its
# run), then reruns E6's data and settings with banks 200 / 40 / 20 (the
# selection and the fit, hence availability of Simultaneous, do not depend on
# the banks).
source("development_experimental/forest_ci_stress_2026-12-08/common.R")
ex <- parse("development_experimental/forest_ci_stress_2026-12-08/blockE.R")
txt <- vapply(ex, function(e) paste(deparse(e, nlines = 1L), collapse = ""), "")
from <- grep("^c_settings <- ", txt); to <- grep("^t0 <- Sys.time", txt) - 1L
OUT <- file.path(HERE, "results", "E"); NS <- 0L
for (i in from:to) eval(ex[[i]], globalenv())
make_banks_orig <- make_banks
make_banks <- function(seed, n, draws = DRAWS) make_banks_orig(seed, n, c(observed = 200L, star = 40L, inner = 20L))
add <- function(case, variant, observed, pass, a = NULL) {
  r <- data.frame(case = case, variant = variant, observed = observed, rows_available = a$row$rows_available,
                  unavailable = paste(unique(paste(a$intervals$target, a$intervals$method)[!a$intervals$available]), collapse = "; "),
                  reasons = a$row$unavailable_reasons)
  r
}
r <- cases$E6()
print(r[, c("rows_available", "unavailable", "reasons")])
utils::write.csv(r, file.path(OUT, "E6_unavailable_recheck.csv"), row.names = FALSE)
