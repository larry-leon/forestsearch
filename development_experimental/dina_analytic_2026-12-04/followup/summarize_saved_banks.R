# Describe existing successful/unsuccessful endpoints, including unknown counts.
# Run from the package root. No learner or resampling calculation is run.
study <- "development_experimental/learner_table1_2026-12-03"
out <- "development_experimental/dina_analytic_2026-12-04/followup/results"
dir.create(out, recursive=TRUE, showWarnings=FALSE)
x <- readRDS(file.path(study, "results/production_records.rds"))
x <- x[x$method %in% c("Calibrated IJ", "Calibrated ordinary"), ]
dist <- function(v) {
  p <- c(0,.05,.25,.50,.75,.95,1)
  ans <- if (any(is.finite(v))) as.numeric(quantile(v, p, na.rm=TRUE, type=1)) else rep(NA_real_,7L)
  setNames(as.list(ans), c("min","p05","p25","median","p75","p95","max"))
}
rows <- split(x, x[c("learner","k","target","method")], drop=TRUE)
summaries <- lapply(rows, function(z) {
  stopifnot(nrow(z)==10000L, !anyDuplicated(z$replicate_id),
    all(is.na(z$outer_draws) | z$outer_draws==500L))
  finite <- is.finite(z$lower_95)
  selected <- z$n_selected > 0L
  count <- z$observed_usable
  roots <- z$usable_roots
  counts <- c(attempted=nrow(z), selected=sum(selected), finite_lower=sum(finite),
    unavailable_lower=sum(!finite), observed_known=sum(!is.na(count)),
    observed_missing_selected=sum(is.na(count) & selected), observed_missing_no_selection=sum(is.na(count) & !selected),
    observed_zero=sum(count==0,na.rm=TRUE), roots_known=sum(!is.na(roots)),
    roots_missing_selected=sum(is.na(roots) & selected), roots_missing_no_selection=sum(is.na(roots) & !selected),
    roots_zero=sum(roots==0,na.rm=TRUE), partial_root_banks=sum(roots < 500L,na.rm=TRUE))
  obs <- dist(count)
  root <- dist(roots)
  names(obs) <- paste0("observed_", names(obs))
  names(root) <- paste0("roots_", names(root))
  data.frame(z[1L,c("learner","k","target","method")], as.list(counts), obs, root, check.names=FALSE)
})
write.csv(do.call(rbind,summaries), file.path(out,"production_bank_summary.csv"), row.names=FALSE, na="")
miss <- x[!is.finite(x$lower_95),]
miss$reason[is.na(miss$reason)] <- "No saved reason"
by_reason <- aggregate(list(trials=miss$replicate_id), miss[c("learner","k","target","method","selection","reason")], length)
write.csv(by_reason,file.path(out,"production_missing_endpoints.csv"), row.names=FALSE)
cat("Archived calibrated rows:",nrow(x),"explicit zero observed target counts:",sum(x$observed_usable==0,na.rm=TRUE),"\n")
