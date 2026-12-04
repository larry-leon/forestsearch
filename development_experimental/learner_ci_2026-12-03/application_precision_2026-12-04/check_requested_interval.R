# Run from the forestsearch root with single-threaded numerical libraries.
# This test uses deterministic endpoint records, one small identical-bank
# comparison on a cached fit, and the saved native Cox interval table.
pkgload::load_all(".", quiet = TRUE)
source("development_experimental/mr_exp_application_precision.R")
study <- "development_experimental/learner_ci_2026-12-03/application_precision_2026-12-04"
mapping <- list(lower = "lower_95", upper = "upper_95",
                "two-sided" = c("lower_95_two_sided", "upper_95_two_sided"))
for (request in names(mapping))
  stopifnot(identical(mr_exp_precision_endpoints(request), mapping[[request]]))
stopifnot(identical(mr_exp_precision_endpoints(), mapping$lower),
          inherits(try(mr_exp_precision_endpoints("90%"), silent = TRUE), "try-error"))

# Equal ordinary SEs give a tolerance of 0.05. The two fits have opposing
# one-sided refinement decisions. IJ failures must never choose a larger rung.
ord <- "calibrated_ordinary"
ij <- "calibrated_ij"
fixture <- expand.grid(fit = c("X", "Y"), rung = c("A", "B", "C"), rep = 1:8,
                       target = c("selected", "complement"), method = c(ord, ij),
                       stringsAsFactors = FALSE)
fixture <- within(fixture, {
  ordinary_se <- 1
  lower_95 <- 0
  upper_95 <- 1
  lower_95_two_sided <- -1
  upper_95_two_sided <- 2
  available <- TRUE
  lower_available <- TRUE
  reason <- NA_character_
})
later <- fixture$rung != "A"
x <- fixture$fit == "X"
selected <- fixture$target == "selected"
fixture$upper_95[x & !selected & later] <- 1.07
fixture$lower_95[!x & selected & later] <- -.07
oscillating <- x & selected & later
fixture$upper_95_two_sided[oscillating] <- 2 + .06 * (-1)^fixture$rep[oscillating]
fixture$lower_95_two_sided[!x & !selected & later] <- -1.07
fixture$lower_95[fixture$method == ij] <- .09 * (-1)^fixture$rep[fixture$method == ij]
fixture <- fixture[rev(seq_len(nrow(fixture))), ]  # pairing must use repetition ID
decisions <- list(lower = c(X = "B", Y = "C"), upper = c(X = "C", Y = "B"),
                  "two-sided" = c(X = "C", Y = "C"))
for (request in names(mapping)) {
  a <- mr_exp_assess_interval(fixture, request)
  d <- a$decisions
  stopifnot(identical(a$endpoints, mapping[[request]]),
            identical(sort(unique(a$endpoint_precision$endpoint)), sort(mapping[[request]])),
            all(d$reporting_rung == decisions[[request]][d$fit]),
            nrow(d) == 2L, all(d$diagnostics_complete), all(nzchar(d$reason)))
}
stopifnot(identical(mr_exp_assess_interval(fixture), mr_exp_assess_interval(fixture, "lower")))
bad_scale <- fixture
bad_scale$ordinary_se[bad_scale$rung == "C"] <- 2
stopifnot(inherits(try(mr_exp_assess_interval(bad_scale), silent = TRUE), "try-error"))
two <- mr_exp_assess_interval(fixture, "two-sided")
p <- subset(two$endpoint_precision, fit == "X" & rung == "B" & target == "selected" & method == ord)
upper <- subset(p, endpoint == "upper_95_two_sided")
stopifnot(nrow(upper) == 1L, upper$status == "above target",
          abs(upper$endpoint_sd - .06 * sqrt(8 / 7)) < 1e-12,
          abs(upper$paired_se - .06 / sqrt(7)) < 1e-12, abs(upper$change) < 1e-12,
          subset(p, endpoint == "lower_95_two_sided")$status == "met",
          subset(two$interval_assessment, fit == "X" & rung == "C" & target == "selected" &
                   method == ord)$status == "above target")

# On the same target, different endpoints can be missing on different chains.
missing <- subset(fixture, fit == "X")
target <- missing$target == "selected" & missing$method == ord
missing$upper_95_two_sided[target & missing$rung == "A" & missing$rep == 2L] <- NA_real_
missing$upper_95_two_sided[target & missing$rung == "B" & missing$rep == 3L] <- NA_real_
missing$lower_95_two_sided[target & missing$rung == "B" & missing$rep == 4L] <- NA_real_
missing$available <- is.finite(missing$upper_95_two_sided) & is.finite(missing$lower_95_two_sided)
zero <- subset(mr_exp_assess_interval(missing)$endpoint_precision,
               rung == "B" & target == "selected" & method == ord)
bad <- subset(mr_exp_assess_interval(missing, "two-sided")$interval_assessment,
              target == "selected" & method == ord)
b <- subset(bad, rung == "B")
c0 <- subset(bad, rung == "C")
stopifnot(nrow(zero) == 1L, zero$endpoint_mean == 0, zero$available == 8L, zero$status == "met",
          nrow(b) == 1L, b$available == 6L, b$paired_n == 5L,
          c0$available == 8L, c0$paired_n == 6L,
          b$status == "incomplete availability", c0$status == "incomplete availability")

# A reporting chain may be used only after the diagnostic decision and only
# at its matching rung. One unavailable final tail retains the finite tail.
reported <- subset(fixture, fit == "X" & rung == "C" & rep == 1L)
reported$rep <- 9L
reported$upper_95_two_sided[reported$target == "complement" & reported$method == ord] <- NA_real_
final_two <- mr_exp_assess_interval(fixture, "two-sided", reported)$final_intervals
end <- subset(final_two, target == "complement" & method == ord)
unmatched <- mr_exp_assess_interval(fixture, "lower", reported)
stopifnot(nrow(final_two) == nrow(reported), !end$requested_available,
          is.finite(end$lower_95_two_sided), end$requested_precision_status == "met",
          end$precision_status == "final two-sided interval unavailable",
          nrow(unmatched$final_intervals) == 0L,
          subset(unmatched$decisions, fit == "X")$reporting_result == "no matching reporting chain")
partial <- mr_exp_assess_interval(subset(fixture, rung != "C"), "two-sided", reported)
stopifnot(all(partial$decisions$reporting_rung == "C"), !any(partial$decisions$diagnostics_complete),
          nrow(partial$final_intervals) == 0L)

# The public entry point uses the same decision, keeps only the evaluated
# rungs and takes its reporting row from stream 9. Stub the chain inputs here
# so exercising the dispatch never allocates banks or fits clinical data.
h <- new.env(parent = globalenv())
sys.source("development_experimental/mr_exp_application_precision.R", envir = h)
h$mr_exp_precision_prepare <- identity
h$mr_exp_precision_provenance <- function(fixed) list(fit = fixed$id)
h$mr_exp_precision_streams <- function(...) lapply(1:9, function(rep) list(rep = rep))
h$mr_exp_precision_banks <- function(subject_id, sizes, streams) list(observed = sizes$rung)
h$mr_exp_precision_chain <- function(fixed, observed, streams) {
  r <- fixture[fixture$fit == fixed$id & fixture$rung == observed &
                 fixture$rep == min(streams$rep, 8L), ]
  if (streams$rep == 9L) r$lower_95 <- -20  # deliberately outside the diagnostics
  list(intervals = r[, setdiff(names(r), c("fit", "rung", "rep"))],
       calibration = list(), sentinel_stream = streams$rep)
}
h$mr_exp_precision_records <- function(analysis, fixed, sizes) analysis$intervals
h$mr_exp_precision_atomic <- function(object, path) invisible(NULL)
for (id in c("X", "Y")) for (request in names(mapping)) {
  args <- list(fit = list(id = id), checkpoint_dir = tempfile("interval-dispatch-"))
  if (request != "lower") args$requested_interval <- request
  got <- do.call(h$mr_exp_application_precision, args)
  stopifnot(got$requested_interval == request, identical(got$original_fit, args$fit),
            got$reporting_rung == decisions[[request]][id],
            identical(got$final_analysis$sentinel_stream, 9L),
            all(got$final_intervals$lower_95 == -20),
            !any(got$diagnostic_intervals$lower_95 == -20),
            all(got$final_intervals$requested_available),
            nrow(got$configurations) == if (got$reporting_rung == "B") 2L else 3L)
}

# A previously documented native Cox fit has all four stored limits on the
# log-hazard-ratio scale. Repeat each archived row purely as a field-mapping
# fixture. Repetitions of identical records do not measure bank variability.
cox_rows <- read.csv(file.path(dirname(study), "results", "intervals.csv"))
cox <- subset(cox_rows, example == "dina")
naive <- subset(cox, method == "Naive unadjusted")
scale <- setNames((naive$upper_95 - naive$lower_95) / (2 * qnorm(.95)), naive$target)
cox <- subset(cox, method %in% c(ord, ij))
cox$ordinary_se <- unname(scale[cox$target])
cox$fit <- "Cox"
cox_panel <- merge(cox, expand.grid(rep = 1:8, rung = c("A", "B"),
                                   stringsAsFactors = FALSE), by = NULL)
for (request in names(mapping)) {
  assessed <- mr_exp_assess_interval(cox_panel, request)$endpoint_precision
  for (field in mapping[[request]]) {
    z <- subset(assessed, rung == "B" & endpoint == field)
    k <- match(paste(z$target, z$method), paste(cox$target, cox$method))
    stopifnot(nrow(z) == 4L, !anyNA(k), all(z$endpoint_mean == cox[[field]][k]),
              all(z$ordinary_se == cox$ordinary_se[k]))
  }
}

# Independent small explicit-bank parity on the cached continuous DINA fit.
# The native entry point attaches MR to its retained selection. Discovery
# stays fixed. Compare both tails and the center on exactly the same matrices.
fit <- readRDS(file.path(study, "inputs", "DINA.rds"))
fixed <- mr_exp_precision_prepare(fit)
sizes <- c(observed = 64L, outer = 40L, inner = 32L)
stream <- mr_exp_precision_streams(428019L, 1L)[[1L]]
banks <- mr_exp_precision_banks(fixed$subject_id, sizes, stream)
refresh <- do.call(mr_exp_precision_chain, c(list(fixed = fixed, streams = stream), banks))
selection <- fit$analysis
opts <- selection$args_call_all$mr_inference_args
selection[["mr_inference"]] <- NULL
opts$draws <- sizes["observed"][[1L]]
native <- mr_exp_forestsearch_ci(selection, mr_inference_args = opts,
  calibration = list(observed_bank = banks$observed, star = banks$star, inner = banks$inner))
cols <- c("target", "method", "estimate", unlist(mapping, use.names = FALSE))
stopifnot(nrow(native$intervals) == 8L, identical(refresh$intervals[cols], native$intervals[cols]),
          identical(refresh$members, native$members),
          identical(refresh$calibration$states, native$calibration$states))
message("Requested interval dispatch, endpoint masking, pairing, finite zeros, saved Cox log-scale ",
        "mapping and exact fixed-fit 64/40/32-bank parity passed.")
