# Small, explicit-bank comparisons. The published learners above the observed
# native MR hook are already fitted; the reference intentionally reassembles
# the native clinical models, independently of the precision helper's cache.
Sys.setenv("_R_CHECK_LIMIT_CORES_" = "TRUE", OPENBLAS_NUM_THREADS = "1",
           OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
pkgload::load_all(".", quiet = TRUE)
source("development_experimental/mr_exp_application_precision.R")
source("development_experimental/learner_ci_2026-12-03/examples.R")
study <- "development_experimental/learner_ci_2026-12-03/application_precision_2026-12-04"
manifest <- read.csv(file.path(study, "results/fit_manifest.csv"))
methods <- c("calibrated_ordinary", "calibrated_ij")
sizes <- c(observed = 64L, outer = 40L, inner = 32L)
limits <- c("estimate", "lower_95", "upper_95", "lower_95_two_sided", "upper_95_two_sided")
streams <- mr_exp_precision_streams(master_seed = 428019L, stream_group = 1L)
other <- mr_exp_precision_streams(master_seed = 428019L, stream_group = 2L)
ids <- unlist(lapply(c(streams, other), function(chain) vapply(chain, paste, "", collapse = ",")))
stopifnot(length(ids) == 54L, !anyDuplicated(ids))

# Check finite numeric differences and the locations of all missing endpoints.
error <- function(a, b) {
  a <- as.numeric(a)
  b <- as.numeric(b)
  stopifnot(length(a) == length(b), identical(is.finite(a), is.finite(b)))
  max(c(0, abs(a[is.finite(a)] - b[is.finite(b)])))
}
check <- function(label, wrapped, banks, repeat_chain = FALSE) {
  fixed <- mr_exp_precision_prepare(wrapped)
  run <- function(b) do.call(mr_exp_precision_chain, c(list(fixed = fixed), b))
  fingerprint <- function(f) digest::digest(f, algo = "sha256", serializeVersion = 2L)
  clinical_before <- fingerprint(fixed$clinical)
  observed_before <- wrapped$analysis$mr_inference
  got <- run(banks)

  saved_selection <- wrapped$analysis
  opts <- saved_selection$args_call_all$mr_inference_args
  opts$draws <- ncol(banks$observed)
  saved_selection[["mr_inference"]] <- NULL
  ref <- mr_exp_forestsearch_ci(saved_selection, mr_inference_args = opts,
    calibration = list(observed_bank = banks$observed, star = banks$star, inner = banks$inner))
  learner_fields <- c("grp.consistency", "df.est", "dina_res", "grf_res", "admission",
                      "subgroup_method", "sg.harm", "sg_focus")
  stopifnot(identical(fixed$original_fit, wrapped$analysis),
            identical(fixed$original_fit$mr_inference, observed_before),
            identical(got$analysis[learner_fields], wrapped$analysis[learner_fields]),
            identical(got$calibration$fit, wrapped$calibration$fit),
            identical(got$members, ref$members), identical(got$subject_id, ref$subject_id),
            identical(got$members$complement, setdiff(seq_along(got$subject_id), got$members$selected)),
            identical(got$analysis$mr_inference$selected_index, ref$analysis$mr_inference$selected_index),
            !is.null(ref$calibration$observed),
            isTRUE(all.equal(got$calibration$observed, ref$calibration$observed, tolerance = 1e-10)),
            isTRUE(all.equal(got$calibration$states, ref$calibration$states, tolerance = 1e-10)),
            identical(got$calibration$parent_counts, ref$calibration$parent_counts),
            identical(fingerprint(fixed$clinical), clinical_before))
  if (repeat_chain) {
    set.seed(9201L)
    invisible(rnorm(25L))
    reproduced <- mr_exp_precision_streams(master_seed = 428019L, stream_group = 1L)[[1L]]
    rerun <- run(mr_exp_precision_banks(fixed$subject_id, sizes, reproduced))
    stopifnot(identical(rerun$intervals, got$intervals),
              identical(rerun$calibration$states, got$calibration$states))
    if (label == "DINA") {
      misaligned <- banks
      rownames(misaligned$star) <- rev(fixed$subject_id)
      stopifnot(inherits(try(run(misaligned), silent = TRUE), "try-error"))
    }
    stopifnot(abs(observed_before$debiased$est - got$analysis$mr_inference$debiased$est) > 1e-8,
              abs(observed_before$debiased$se_ij_two_term -
                  got$analysis$mr_inference$debiased$se_ij_two_term) > 1e-8)
  }
  a <- got$intervals
  b <- ref$intervals
  stopifnot(identical(a[, c("target", "method", "available", "reason", "observed_usable",
                            "usable_roots", "observed_ij_source")],
                      b[, c("target", "method", "available", "reason", "observed_usable",
                            "usable_roots", "observed_ij_source")]))
  rows <- lapply(seq_len(nrow(a)), function(i) {
    endpoint_error <- error(unlist(a[i, limits]), unlist(b[i, limits]))
    stopifnot(endpoint_error < 1e-10)
    obs_scale <- function(x) if (isTRUE(fixed$clinical$log_scale)) log(x) else x
    m <- if (a$target[i] == "selected") ref$analysis$mr_inference else
      ref$analysis$mr_inference$complement
    if (a$method[i] %in% methods)
      stopifnot(error(a$estimate[i], obs_scale(m$debiased$est)) < 1e-10)
    data.frame(fixture = label, a[i, c("target", "method", "estimate", "lower_95", "available",
                                        "reason", "observed_usable", "usable_roots", "observed_ij_source")],
               draws_observed = ncol(banks$observed), draws_outer = ncol(banks$star),
               draws_inner = ncol(banks$inner), max_center_or_limit_error = endpoint_error,
               log_working_scale = fixed$clinical$log_scale)
  })
  do.call(rbind, rows)
}

wrappers <- setNames(lapply(c("DINA", "GRF"), function(x) readRDS(
  file.path(study, "inputs", paste0(x, ".rds")))), c("DINA", "GRF"))
checks <- list()
for (learner in names(wrappers)) {
  z <- wrappers[[learner]]
  stopifnot(identical(manifest$clinical_sha256[manifest$learner == learner],
                      digest::digest(z$calibration$fit, algo = "sha256", serializeVersion = 2L)))
  banks <- mr_exp_precision_banks(z$subject_id, sizes, streams[[1L]])
  bigger <- mr_exp_precision_banks(z$subject_id, sizes + 8L, streams[[1L]])
  stopifnot(all(vapply(names(banks), function(nm)
    identical(banks[[nm]], bigger[[nm]][, seq_len(ncol(banks[[nm]])), drop = FALSE]), logical(1))))
  checks[[learner]] <- check(learner, z, banks, repeat_chain = TRUE)
}

# The same deterministic complement-exhaustion construction as the accepted
# follow-up fixture. Its root counts exercise the separate observed-count guard.
z <- wrappers$DINA
clinical <- z$calibration$fit
unique_rows <- !duplicated(lapply(clinical$candidates, sort))
B <- clinical$Psi[, which(unique_rows), drop = FALSE]
direction <- function(increments) as.vector(B %*% solve(crossprod(B), increments))
whole <- direction(ifelse(clinical$sizes[unique_rows] == length(z$subject_id), 20, 0))
none <- direction(rep(-25, ncol(B)))
no_comp <- outer(whole, seq(.9, 1.1, length.out = 24L))
one_comp <- no_comp
one_comp[, 1L] <- 0
banks <- mr_exp_precision_banks(z$subject_id, sizes, streams[[2L]])
banks$star[, 1L] <- banks$inner[, 1L] <- whole
banks$star[, 2L] <- banks$inner[, 2L] <- none
for (count in 0:1) {
  banks$observed <- if (count == 0L) no_comp else one_comp
  label <- paste0("DINA_control_", count)
  checks[[label]] <- check(label, z, banks)
  iv <- checks[[label]]
  comp <- subset(iv, method %in% methods & target == "complement")
  sub <- subset(iv, method %in% methods & target == "selected")
  native <- subset(iv, !method %in% methods & target == "complement")
  stopifnot(all(comp$observed_usable == count), all(comp$usable_roots > 0L),
            all(comp$available == (count > 0L)), all(is.finite(comp$lower_95) == (count > 0L)),
            all(native$available), all(sub$available), all(sub$observed_usable == 24L))
  if (count == 0L) stopifnot(all(grepl("zero usable", comp$reason)))
}

# One existing 180-subject native survival example. One small chain on the
# log-hazard-ratio working scale suffices for the non-Gaussian entry check.
args <- learner_ci_examples()$dina
args$calibration <- list(outer_draws = 30L, inner_draws = 24L, seed = 711L)
cox <- do.call(mr_exp_forestsearch_ci, args)
stopifnot(isTRUE(cox$analysis$mr_inference$log_scale))
checks$Cox_DINA <- check("Cox_DINA", cox, mr_exp_precision_banks(cox$subject_id, sizes, streams[[3L]]))
stopifnot(all(checks$Cox_DINA$available), all(checks$Cox_DINA$log_working_scale))

# Known-answer decision arithmetic. Split alternating signed offsets across
# eight pairs so their sample SD is the amplitude times sqrt(8/7); the
# paired SE of a mean difference is the change in amplitude divided by sqrt(7).
sgn <- rep(c(-1, 1), 4L)
panel <- function(target, method, rung, lower, reason = NA_character_) {
  data.frame(fit = "known", target, method, rung, rep = seq_len(8L),
             lower_95 = lower, ordinary_se = 1, reason, available = is.finite(lower))
}
ord <- "calibrated_ordinary"
both <- function(rung, selected, complement) rbind(panel("selected", ord, rung, selected),
                                                  panel("complement", ord, rung, complement))
fixture <- rbind(both("A", .04 * sgn, rep(0, 8L)),
                 both("B", .06 * sgn, .03 + .01 * sgn),
                 both("C", rep(-.06, 8L), .03 + .01 * sgn))
ij_a <- ij_b <- .01 * sgn
ij_a[7L] <- ij_b[8L] <- NA_real_
zero_reason <- unique(na.omit(checks$DINA_control_0$reason[checks$DINA_control_0$method %in% methods]))
stopifnot(length(zero_reason) == 1L)
fixture <- rbind(fixture, panel("complement", "calibrated_ij", "A", ij_a,
                               ifelse(is.na(ij_a), zero_reason, NA_character_)),
                 panel("complement", "calibrated_ij", "B", ij_b,
                       ifelse(is.na(ij_b), zero_reason, NA_character_)))
# Zero is a finite one-sided lower endpoint even if the paired two-sided CI
# is unavailable. Reverse the rows to exercise pairing by repetition ID.
fixture$available[which(fixture$lower_95 == 0)] <- FALSE
known <- mr_exp_precision_summary(fixture[rev(seq_len(nrow(fixture))), ])
first <- subset(known, target == "complement" & method == ord & rung == "A")
sg <- subset(known, target == "selected" & rung == "B")
cp <- subset(known, target == "complement" & method == ord & rung == "B")
last <- subset(known, target == "selected" & rung == "C")
partial <- subset(known, method == "calibrated_ij" & rung == "B")
stopifnot(first$available == 8L, first$status == "baseline only",
          is.na(first$change), is.na(first$paired_se), first$paired_n == 0L,
          sg$status == "above target", sg$endpoint_sd / sqrt(8) < .05,
          abs(sg$endpoint_sd - .06 * sqrt(8 / 7)) < 1e-12, abs(sg$change) < 1e-12,
          abs(sg$paired_se - .02 / sqrt(7)) < 1e-12, sg$paired_n == 8L,
          cp$status == "met", abs(cp$endpoint_sd - .01 * sqrt(8 / 7)) < 1e-12,
          abs(cp$change - .03) < 1e-12, abs(cp$paired_se - .01 / sqrt(7)) < 1e-12,
          last$status == "above target", last$endpoint_sd == 0,
          abs(last$change + .06) < 1e-12, abs(last$paired_se - .06 / sqrt(7)) < 1e-12,
          partial$status == "incomplete availability", partial$attempted == 8L,
          partial$available == 7L, partial$paired_n == 6L, partial$change == 0,
          sum(fixture$reason %in% zero_reason) == 2L)

# Use the previously tested Poisson-field native option on the *same* saved
# GRF discovery fit. The Gaussian-only workflow should stop before any chain.
selection <- wrappers$GRF$analysis
opts <- selection$args_call_all$mr_inference_args
selection[["mr_inference"]] <- NULL
opts$draws <- 64L
opts$multiplier <- "poisson"
opts$ci_method <- "field"
opts$field_R_out <- 40L
opts$field_R_in <- 25L
poisson <- mr_exp_forestsearch_ci(selection, mr_inference_args = opts)
cal <- subset(poisson$intervals, method %in% methods)
original <- subset(poisson$intervals, method == "Original normal MR-IJ")
checkpoint <- tempfile("unused-poisson-precision-")
refusal <- tryCatch(mr_exp_application_precision(poisson, checkpoint, workers = 1L), error = identity)
stopifnot(identical(poisson$members, wrappers$GRF$members), all(original$available),
          all(!cal$available & grepl("Gaussian", cal$reason, ignore.case = TRUE)),
          inherits(refusal, "error"), grepl("non-Gaussian", conditionMessage(refusal)),
          !file.exists(checkpoint))
message("Known endpoint SD, paired SE, refinement and missing/zero-bound checks passed; ",
        "the public workflow preserved the native Gaussian-only restriction.")
result <- do.call(rbind, checks)
write.csv(result, file.path(study, "results/validation.csv"), row.names = FALSE, na = "")
print(result[result$method %in% methods,
             c("fixture", "target", "method", "observed_usable", "usable_roots",
               "available", "max_center_or_limit_error")], row.names = FALSE)
