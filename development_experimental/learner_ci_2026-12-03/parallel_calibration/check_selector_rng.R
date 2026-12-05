# Isolate the deterministic Rcpp scan in one unseeded multisession worker.
# No data fit, calibration or multiplier draws enter this check.
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
.libPaths(c(normalizePath(args[1L]), .libPaths()))
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(dirname(here), "gbsg_application_2026-12-04/forest_v02/forest_parallel.R"))
selector <- environment(forest_mr_fixed_ci)$selector
admission <- list(effect_floor = 0, consistency = list(c_cons = 0, p_star = 0.9))
scan <- selector(list(se_sub = c(1, 1)), admission, digits = 2L)
beta <- cbind(tie = c(3, 3), second = c(2, 4), none = c(-1, -2))
options(future.rng.onMisuse = "error")
future::plan(future::multisession, workers = I(1L))
result <- future::value(future::future({
  before <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  winners <- scan(beta)
  after <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  data.frame(worker_pid = Sys.getpid(), rng_before = before, rng_after = after,
             tie = winners[1L], second = winners[2L], none = winners[3L])
}, globals = list(scan = scan, beta = beta), packages = "forestsearch", seed = FALSE))
future::plan(future::sequential)
stopifnot(result$worker_pid != Sys.getpid(), !result$rng_before, !result$rng_after,
          identical(result$tie, 1L), identical(result$second, 2L), is.na(result$none))
utils::write.csv(result, file.path(here, "validation_selector_rng.csv"), row.names = FALSE)
print(result)
