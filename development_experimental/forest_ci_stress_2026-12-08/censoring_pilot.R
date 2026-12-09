# Block B censoring pilot: mean events per trial (n = 500, 20 trials per pool,
# IDs 50001-50020 / 60001-60020) at cens_adjust = log(1.5) and heavier values.
source("development_experimental/forest_ci_stress_2026-12-08/common.R")
D <- list(h10 = read_dgm("h10"), h15 = read_dgm("h15"))
grid <- c(log(1.5), log(1), log(0.75), log(0.6), log(0.5), log(0.4), log(0.3), log(0.25))
out <- do.call(rbind, parallel::mclapply(grid, function(cv) {
  do.call(rbind, lapply(names(D), function(p) {
    ids <- if (p == "h10") 50001:50020 else 60001:60020
    ev <- vapply(ids, function(id) sum(make_trial(D[[p]], id, 500L, cv)$event_sim), 1)
    data.frame(pool = p, cens_adjust = cv, exp_cens = exp(cv), mean_events = mean(ev))
  }))
}, mc.cores = length(grid)))
out$ratio_to_baseline <- out$mean_events / ave(ifelse(out$cens_adjust == log(1.5), out$mean_events, NA), out$pool, FUN = function(x) max(x, na.rm = TRUE))
print(out)
dir.create("development_experimental/forest_ci_stress_2026-12-08/results/B", recursive = TRUE, showWarnings = FALSE)
write.csv(out, "development_experimental/forest_ci_stress_2026-12-08/results/B/censoring_pilot.csv", row.names = FALSE)
