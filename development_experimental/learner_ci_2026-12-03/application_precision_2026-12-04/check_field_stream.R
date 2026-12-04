# Focused optional-field reproducibility check on the existing saved DINA
# selection. Only its native inference options are varied in these test copies.
pkgload::load_all(".", quiet = TRUE)
source("development_experimental/mr_exp_application_precision.R")
study <- "development_experimental/learner_ci_2026-12-03/application_precision_2026-12-04"
snapshot <- readRDS(file.path(study, "inputs", "DINA.rds"))
discovery <- snapshot$analysis
discovery[["mr_inference"]] <- NULL
discovery$args_call_all$seedit <- NULL
streams <- mr_exp_precision_streams(1516L, 1L)[[1L]]
sizes <- data.frame(observed = 48L, outer = 40L, inner = 32L)
banks <- mr_exp_precision_banks(snapshot$subject_id, sizes, streams)
options <- list(ci_method = "field", multiplier = "gaussian", draws = sizes$observed,
                include_complement = TRUE, field_R_out = 40L, field_R_in = 32L,
                field_recovery = TRUE, field_decompose = TRUE)

reference <- function(options) {
  getFromNamespace(".fs_preserve_rng", "forestsearch")()
  assign(".Random.seed", streams$observed, envir = .GlobalEnv)
  mr_exp_forestsearch_ci(discovery, mr_inference_args = options, calibration =
    list(observed_bank = banks$observed, star = banks$star, inner = banks$inner))
}
run <- function(fixed, kind, seed) {
  RNGkind(kind, "Inversion", "Rejection")
  set.seed(seed)
  previous <- .Random.seed
  z <- do.call(mr_exp_precision_chain, c(list(fixed = fixed), banks, list(streams = streams)))
  stopifnot(identical(.Random.seed, previous))
  z
}
# Timers are wall-clock measurements. Every other native numerical field
# output, including complement, joint and recovery details, must agree.
omit_timers <- function(x) {
  if (!is.list(x)) return(x)
  x[["timing_seconds"]] <- NULL
  lapply(x, omit_timers)
}
bounds <- c("lower_95", "upper_95", "lower_95_two_sided", "upper_95_two_sided")
checks <- lapply(c("unseeded", "seeded"), function(configuration) {
  if (configuration == "seeded") options$seed <- 751L
  native <- reference(options)
  fixed <- mr_exp_precision_prepare(native)
  mt <- run(fixed, "Mersenne-Twister", 7L)
  le <- run(fixed, "L'Ecuyer-CMRG", 10L)
  field_parts <- function(z) omit_timers(z$analysis$mr_inference$field)
  stopifnot(identical(mt$intervals, le$intervals), identical(field_parts(mt), field_parts(le)),
            identical(mt$calibration$states, le$calibration$states),
            isTRUE(all.equal(field_parts(native), field_parts(mt), tolerance = 1e-12)),
            isTRUE(all.equal(native$intervals, mt$intervals, tolerance = 1e-12)),
            identical(native$calibration$states, mt$calibration$states),
            identical(mt$calibration$native_field_stream$start, streams$observed))
  delta <- as.matrix(mt$intervals[bounds]) - as.matrix(native$intervals[bounds])
  field <- mt$intervals[mt$intervals$method == "Native field", ]
  data.frame(configuration, field_seed = if (is.null(options$seed)) NA_integer_ else options$seed,
             native_endpoint_count = sum(is.finite(delta)), max_endpoint_difference = max(abs(delta), na.rm = TRUE),
             selected_field_lower = field$lower_95[field$target == "selected"],
             complement_field_lower = field$lower_95[field$target == "complement"],
             different_caller_rng_identical = TRUE, native_field_and_states_match = TRUE)
})
write.csv(do.call(rbind, checks), file.path(study, "results", "native_field_stream.csv"),
          row.names = FALSE, na = "")
