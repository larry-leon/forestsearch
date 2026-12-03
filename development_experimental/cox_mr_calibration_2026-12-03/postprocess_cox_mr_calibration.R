#!/usr/bin/env Rscript
# Deterministic tables from the completed five-method checkpoint output.
# Adds the ordinary unadjusted CI from saved estimates/model SEs and labels the
# F1-calibrated nested-MR procedure explicitly; no trial or resampling is run.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("usage: Rscript postprocess_cox_mr_calibration.R INPUT_DIR OUTPUT_DIR")
input_dir <- normalizePath(args[[1L]], mustWork = TRUE)
output_dir <- normalizePath(args[[2L]], mustWork = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
res <- read.csv(file.path(input_dir, "trial_method_results.csv"), check.names = FALSE)
if (!nrow(res)) stop("trial_method_results.csv is empty")
required <- c("design", "trial_id", "selected_index", "target", "truth_log_hr",
  "estimate_naive", "estimate_mr", "model_se", "ij_se")
if (!all(required %in% names(res))) stop("source result table lacks required fields")

# One deterministic ordinary-scale CI per trial and target, using exactly the
# point estimate, selected identity, and fitted SE already recorded by inference.
base <- res[!duplicated(res[c("design", "trial_id", "target")]), , drop = FALSE]
z1 <- stats::qnorm(.95); z2 <- stats::qnorm(.975)
naive <- base
naive$method <- "Naive unadjusted"
naive$lower_95 <- naive$estimate_naive - z1 * naive$model_se
naive$upper_95 <- naive$estimate_naive + z1 * naive$model_se
naive$lower_95_two_sided <- naive$estimate_naive - z2 * naive$model_se
naive$upper_95_two_sided <- naive$estimate_naive + z2 * naive$model_se
naive$lower_covered <- naive$lower_95 <= naive$truth_log_hr
naive$upper_covered <- naive$upper_95 >= naive$truth_log_hr
naive$two_sided_covered <- naive$lower_95_two_sided <= naive$truth_log_hr &
  naive$upper_95_two_sided >= naive$truth_log_hr
naive$width_two_sided <- naive$upper_95_two_sided - naive$lower_95_two_sided
naive$lower_distance_from_mr <- naive$estimate_mr - naive$lower_95
naive$upper_distance_from_mr <- naive$upper_95 - naive$estimate_mr
naive$critical_value <- z1

res$method[res$method == "Calibrated IJ"] <- "Nested MR calibrated IJ"
res6 <- rbind(res, naive[names(res)])
method_order <- c("Naive unadjusted", "Original normal MR-IJ",
  "Nested MR calibrated IJ", "Iterated calibrated IJ",
  "Simultaneous", "MR-shifted simultaneous")
res6$method <- factor(res6$method, levels = method_order)
res6 <- res6[order(res6$design, res6$target, res6$trial_id, res6$method), ]
res6$method <- as.character(res6$method)
if (anyNA(res6$method) || anyDuplicated(res6[c("design", "trial_id", "target", "method")]))
  stop("expected exactly one row per method/trial/target")
if (!setequal(unique(res6$method), method_order)) stop("six-method set is incomplete")
res6$bias_adjustment_mr_minus_naive <- res6$estimate_mr - res6$estimate_naive
procedure_center <- ifelse(res6$method %in% c("Naive unadjusted", "Simultaneous"),
                           res6$estimate_naive, res6$estimate_mr)
res6$lower_deduction_from_procedure_estimate <- procedure_center - res6$lower_95
res6$upper_addition_from_procedure_estimate <- res6$upper_95 - procedure_center
write.csv(res6, file.path(output_dir, "trial_method_results.csv"), row.names = FALSE)

groups <- split(res6, list(res6$design, res6$target, res6$method), drop = TRUE)
summary_rows <- lapply(groups, function(d) {
  n <- nrow(d); pl <- mean(d$lower_covered); pu <- mean(d$upper_covered)
  p2 <- mean(d$two_sided_covered)
  data.frame(design=d$design[[1]], target=d$target[[1]], method=d$method[[1]],
    attempted=n, interval_available=n,
    lower_covered=sum(d$lower_covered), lower_coverage=pl, lower_mcse=sqrt(pl*(1-pl)/n),
    upper_covered=sum(d$upper_covered), upper_coverage=pu, upper_mcse=sqrt(pu*(1-pu)/n),
    two_sided_covered=sum(d$two_sided_covered), two_sided_coverage=p2,
    two_sided_mcse=sqrt(p2*(1-p2)/n),
    mean_naive_bias=mean(d$naive_bias), se_naive_bias=stats::sd(d$naive_bias)/sqrt(n),
    mean_mr_bias=mean(d$mr_bias), se_mr_bias=stats::sd(d$mr_bias)/sqrt(n),
    mean_lower=mean(d$lower_95), mean_upper=mean(d$upper_95),
    mean_width_two_sided=mean(d$width_two_sided),
    mean_lower_deduction=mean(d$lower_deduction_from_procedure_estimate),
    mean_upper_addition=mean(d$upper_addition_from_procedure_estimate),
    mean_bias_adjustment_mr_minus_naive=mean(d$bias_adjustment_mr_minus_naive),
    mean_lower_distance_from_mr=mean(d$lower_distance_from_mr),
    mean_upper_distance_from_mr=mean(d$upper_distance_from_mr),
    mean_model_se=mean(d$model_se), mean_ij_se=mean(d$ij_se), stringsAsFactors=FALSE)
})
summary6 <- do.call(rbind, summary_rows)
summary6$method <- factor(summary6$method, levels=method_order)
summary6 <- summary6[order(summary6$design, summary6$target, summary6$method), ]
summary6$method <- as.character(summary6$method)
write.csv(summary6, file.path(output_dir, "summary_by_design_target_method.csv"), row.names=FALSE)

# Conditional selection-identity summaries are descriptive and use the same
# selected-target truth map as the primary marginal rows.
groups_h <- split(res6, list(res6$design, res6$target, res6$selected_label, res6$method), drop=TRUE)
summ_h <- lapply(groups_h, function(d) {
  n <- nrow(d); pl <- mean(d$lower_covered); pu <- mean(d$upper_covered); p2 <- mean(d$two_sided_covered)
  data.frame(design=d$design[[1]], target=d$target[[1]], selected_label=d$selected_label[[1]],
    method=d$method[[1]], n=n, lower_covered=sum(d$lower_covered), lower_coverage=pl,
    lower_mcse=sqrt(pl*(1-pl)/n), upper_covered=sum(d$upper_covered), upper_coverage=pu,
    upper_mcse=sqrt(pu*(1-pu)/n), two_sided_covered=sum(d$two_sided_covered),
    two_sided_coverage=p2, two_sided_mcse=sqrt(p2*(1-p2)/n), stringsAsFactors=FALSE)
})
write.csv(do.call(rbind, summ_h), file.path(output_dir, "summary_by_design_target_method_selected_identity.csv"), row.names=FALSE)

# Paired Monte Carlo SEs compare the trial-level binary coverage difference.
comparisons <- list(); mnames <- method_order
for (des in unique(res6$design)) for (tar in unique(res6$target)) {
  dd <- res6[res6$design==des & res6$target==tar, ]
  for (ep in c("lower_covered", "upper_covered", "two_sided_covered"))
    for (a in seq_along(mnames)) for (b in seq_along(mnames)) if (a < b) {
      aa <- dd[dd$method==mnames[[a]], c("trial_id", ep)]
      bb <- dd[dd$method==mnames[[b]], c("trial_id", ep)]
      mm <- merge(aa, bb, by="trial_id", suffixes=c("_a", "_b"))
      dif <- as.numeric(mm[[paste0(ep,"_a")]]) - as.numeric(mm[[paste0(ep,"_b")]])
      comparisons[[length(comparisons)+1L]] <- data.frame(design=des,target=tar,endpoint=ep,
        method_a=mnames[[a]],method_b=mnames[[b]],n_paired=length(dif),
        coverage_difference_a_minus_b=mean(dif),paired_mcse=stats::sd(dif)/sqrt(length(dif)))
    }
}
write.csv(do.call(rbind, comparisons), file.path(output_dir, "paired_coverage_comparisons.csv"), row.names=FALSE)

# Observed and first-layer IJ source/fallback counts are available in saved
# checkpoints. F2 source counts were not retained by the computation.
cks <- list.files(file.path(input_dir,"checkpoints"), pattern="^[a-z]+_[0-9]{4}\\.rds$", full.names=TRUE)
if (length(cks)) {
  source_rows <- list()
  for (f in cks) {
    x <- readRDS(f); if (!identical(x$status,"ok")) next
    for (target in c("selected","complement")) {
      src <- if (target=="selected") x$result$observed$sub_ij_source else x$result$observed$comp_ij_source
      source_rows[[length(source_rows)+1L]] <- data.frame(design=x$design,layer="observed",
        target=target,source=if(is.null(src)||!length(src)) NA_character_ else as.character(src)[1],n=1L)
      f1 <- x$result$first_level
      srcvec <- if (target=="selected") f1$ij_sub_source else f1$ij_comp_source
      ok <- f1$status=="ok" & !is.na(srcvec) & nzchar(srcvec)
      if (any(ok)) source_rows[[length(source_rows)+1L]] <- data.frame(design=x$design,
        layer="first_level",target=target,source=as.character(srcvec[ok]),n=1L)
    }
  }
  raw <- do.call(rbind,source_rows)
  src <- aggregate(n ~ design + layer + target + source, raw, sum)
  den <- aggregate(n ~ design + layer + target, raw, sum); names(den)[4] <- "denominator"
  src <- merge(src,den,by=c("design","layer","target"),all.x=TRUE)
  src$frequency <- src$n/src$denominator
  src$second_level_frequency_retained <- FALSE
  write.csv(src,file.path(output_dir,"ij_source_frequencies.csv"),row.names=FALSE)
} else if (file.exists(file.path(input_dir,"ij_source_frequencies.csv"))) {
  # Compact review bundles carry the already checkpoint-derived source table.
  file.copy(file.path(input_dir,"ij_source_frequencies.csv"),
            file.path(output_dir,"ij_source_frequencies.csv"), overwrite=TRUE)
}
if (file.exists(file.path(input_dir,"trial_diagnostics.csv"))) {
  td <- read.csv(file.path(input_dir,"trial_diagnostics.csv"),check.names=FALSE)
  selrows <- lapply(split(td,td$design),function(d) {
    n <- nrow(d); g1 <- sum(d$observed_selected==1L); g2 <- sum(d$observed_selected==2L)
    data.frame(design=d$design[[1]],datasets=n,selected_g1=g1,selected_g2=g2,
      selection_probability_g1=g1/n,selection_probability_g2=g2/n,
      f1_reselection_rate=mean(d$first_level_reselection,na.rm=TRUE),
      f1_reselection_mcse=stats::sd(d$first_level_reselection,na.rm=TRUE)/sqrt(sum(is.finite(d$first_level_reselection))),
      conditional_f2_reselection_rate=mean(d$mean_conditional_reselection,na.rm=TRUE),
      conditional_f2_reselection_mcse=stats::sd(d$mean_conditional_reselection,na.rm=TRUE)/sqrt(sum(is.finite(d$mean_conditional_reselection))))
  })
  write.csv(do.call(rbind,selrows),file.path(output_dir,"selection_reselection_summary.csv"),row.names=FALSE)
}
cat(sprintf("PASS: wrote six-method results from %d saved dataset records; no data or multiplier draws generated\n",
  length(unique(paste(res6$design, res6$trial_id, sep="/")))))
