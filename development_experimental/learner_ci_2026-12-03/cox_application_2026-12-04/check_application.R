# Run from the repository root after the worked example has finished. All
# statistical results are read from disk. A cache miss aborts the resume check.
# Use --records-only when reviewing compact outputs without local checkpoints.
pkgload::load_all(".", quiet = TRUE)
source("development_experimental/mr_exp_application_precision.R")
study <- "development_experimental/learner_ci_2026-12-03/cox_application_2026-12-04"
archive <- file.path(study, "results")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
records_only <- identical(args, "--records-only")
checkpoint <- if (length(args) && !records_only) args[[1L]] else "dev/scratch/cox_application_20261204"
tab <- function(name) read.csv(file.path(archive, paste0(name, ".csv")), na.strings = c("NA", ""))
read_final <- function(id) readRDS(file.path(archive, paste0("final_", id, ".rds")))
sha <- function(x) digest::digest(x, "sha256", serializeVersion = 2L)
file_sha <- function(x) digest::digest(file = x, algo = "sha256")
key <- function(x, fields) do.call(paste, c(x[fields], sep = "|"))
align <- function(left, right, fields) {
  a <- key(left, fields)
  b <- key(right, fields)
  stopifnot(!anyDuplicated(a), !anyDuplicated(b), setequal(a, b))
  right[match(a, b), , drop = FALSE]
}
error <- function(a, b) {
  a <- unname(as.numeric(a)); b <- unname(as.numeric(b))
  stopifnot(length(a) == length(b), identical(is.na(a), is.na(b)),
            identical(is.infinite(a), is.infinite(b)), identical(a[is.infinite(a)], b[is.infinite(b)]))
  max(c(0, abs(a[is.finite(a)] - b[is.finite(b)])))
}

inputs <- file.path(study, "inputs", paste0(c("DINA", "GRF"), ".rds"))
groups <- c(DINA = 3L, GRF = 4L)
source(file.path(study, "cox_application.R"))
fits <- setNames(lapply(inputs, readRDS), names(groups))
plan <- readRDS(file.path(archive, "preflight.rds"))
fixed <- lapply(fits, mr_exp_precision_prepare)
pre <- lapply(fixed, mr_exp_precision_provenance)
stopifnot(identical(pre, plan$provenance), identical(groups, plan$stream_groups),
          plan$master_seed == 20261204L, identical(plan$requested_interval, "two-sided"),
          identical(plan$ladder, mr_exp_precision_ladder()))
final <- lapply(setNames(names(groups), names(groups)), read_final)
manifest <- tab("fit_manifest")
by_arm <- tab("target_arm_counts")
stream_table <- tab("stream_manifest")
d <- tab("chains")
ends <- tab("endpoint_precision")
intervals <- tab("interval_assessment")
report <- tab("final_intervals")
hr <- align(report, tab("hr_intervals"), c("fit", "target", "method"))
decisions <- tab("decisions")
parents <- tab("parent_counts")
local_ids <- names(groups)
two <- c("lower_95_two_sided", "upper_95_two_sided")
limits <- c("estimate", "lower_95", "upper_95", two)
methods <- c("Naive unadjusted", "Original normal MR-IJ", "calibrated_ordinary", "calibrated_ij")
calibrated <- c("calibrated_ordinary", "calibrated_ij")
raw <- readRDS("development_experimental/cox_s4_maxeffcons_pilot_2026-12-03/results/trial_01.rds")[
  seq_len(180L), c("id", "y_sim", "event_sim", "treat_sim", "age", "pgr", "meno", "grade")]
raw$age55 <- as.integer(raw$age >= 55)
raw$pgr50 <- as.integer(raw$pgr >= 50)
records <- list()
passed <- function(check, items, discrepancy = 0) {
  records[[length(records) + 1L]] <<- data.frame(check, items, maximum_absolute_error = discrepancy)
}

# Reconstruct stream numbers 19--36 directly from the stated master seed.
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(20261204L)
state <- .Random.seed
for (i in seq_len(18L)) state <- parallel::nextRNGStream(state)
for (id in local_ids) {
  fx <- fixed[[id]]
  f <- final[[id]]
  m <- manifest[manifest$fit == id, ]
  true_members <- if (id == "DINA") which(raw$age < 55) else which(raw$meno <= 0 & raw$grade <= 2)
  stopifnot(identical(unname(plan$fit_files_sha256[id]), file_sha(inputs[match(id, local_ids)])),
            identical(sha(raw), m$data_sha256), identical(as.character(raw$id), fx$subject_id),
            identical(sha(fx$clinical$Psi), m$influence_sha256),
            identical(fx$clinical$log_scale, TRUE), identical(fx$members$selected, true_members),
            identical(fx$members$complement, setdiff(seq_len(nrow(raw)), true_members)),
            identical(fx$clinical, f$analysis$calibration$fit),
            identical(fx$subject_id, f$analysis$subject_id), identical(fx$members, f$analysis$members))
  learner_slots <- intersect(names(fx$original_fit), c("grp.consistency", "df.est", "dina_res",
                            "grf_res", "admission", "subgroup_method", "sg.harm", "sg_focus"))
  stopifnot(identical(sha(fx$original_fit[learner_slots]), sha(f$analysis$analysis[learner_slots])))
  for (target in names(fx$members)) for (arm in 0:1) {
    ii <- fx$members[[target]]
    ii <- ii[raw$treat_sim[ii] == arm]
    found <- by_arm[by_arm$fit == id & by_arm$target == target & by_arm$treat_sim == arm, ]
    stopifnot(nrow(found) == 1L, found$subjects == length(ii), found$events == sum(raw$event_sim[ii]))
  }
  for (rep in 1:9) {
    star <- parallel::nextRNGSubStream(state)
    streams <- list(observed = state, star = star, inner = parallel::nextRNGSubStream(star))
    rows <- stream_table[stream_table$fit == id & stream_table$rep == rep, ]
    stopifnot(identical(streams, plan$streams[[id]][[rep]]), nrow(rows) == 3L,
              identical(rows$state[match(names(streams), rows$component)],
                        unname(vapply(streams, paste, collapse = " ", FUN.VALUE = ""))))
    if (rep == 9L) stopifnot(identical(streams, f$streams),
                             identical(streams, f$analysis$calibration$bank_streams))
    state <- parallel::nextRNGStream(state)
  }
  idx <- fx$original_fit$mr_inference$selected_index
  sizes <- sqrt(colSums(fx$clinical$Psi^2))
  scales <- c(selected = unname(sizes[idx]),
              complement = unname(sizes[idx + length(fx$clinical$labels)]))
  z <- d[d$fit == id, ]
  stopifnot(error(z$ordinary_se, scales[z$target]) < 1e-12)
}
stopifnot(nrow(stream_table) == 54L, !anyDuplicated(stream_table$state))
passed("fixed source, fitted learner, ordered family, clinical influences and subject IDs", 2L)
passed("subjects and observed events by target and treatment arm", nrow(by_arm))
passed("independently reconstructed substream states, including reserved reporting streams", nrow(stream_table))

# Compare working-scale bounds to the original final object and verify each HR
# presentation column without transforming any reference SE or precision rule.
hr_error <- 0
log_error <- 0
for (id in local_ids) {
  rows <- report[report$fit == id, ]
  native <- align(rows, final[[id]]$analysis$intervals, c("target", "method"))
  stopifnot(setequal(rows$method, methods), nrow(rows) == 8L,
            identical(as.character(rows$reason), as.character(native$reason)),
            identical(rows$available, native$available), all(rows$rep == 9L))
  for (field in limits) log_error <- max(log_error, error(rows[[field]], native[[field]]))
}
for (field in limits) {
  converted <- hr[[paste0("hr_", field)]]
  hr_error <- max(hr_error, error(converted, exp(report[[field]])))
}
stopifnot(log_error < 1e-11, hr_error < 1e-11,
          identical(hr$requested_available, is.finite(report[[two[1L]]]) & is.finite(report[[two[2L]]])),
          identical(as.character(hr$reason), as.character(report$reason)),
          identical(hr$requested_precision_status, report$requested_precision_status))
passed("all final log-HR estimates and limits versus native results, including missingness", nrow(report) * 5L, log_error)
passed("exponentiated estimates and all four limits, with native availability and reasons", nrow(hr) * 5L, hr_error)

# A presentation-only fixture exercises a missing upper reporting limit even
# if this particular application has all finite bounds.
display_fixture <- report[1:2, ]
display_fixture$upper_95_two_sided[1L] <- NA_real_
display_fixture$requested_available[1L] <- FALSE
display_fixture$reason[1L] <- "Unavailable upper endpoint (display check)"
mapped <- cox_application_hr(display_fixture, ends)
stopifnot(nrow(mapped) == 2L, is.na(mapped$hr_upper_95_two_sided[1L]),
          !mapped$requested_available[1L], identical(mapped$reason, display_fixture$reason),
          identical(mapped$hr_lower_95_two_sided, exp(display_fixture$lower_95_two_sided)),
          identical(mapped$requested_precision_status, display_fixture$requested_precision_status))
passed("presentation-only missing upper bound preserves its lower bound, reason and precision status", 1L)

# Paired differences use repetition IDs. Even if a companion endpoint is
# missing, the estimator and denominator for this endpoint remain its own.
cell_count <- nrow(unique(d[c("fit", "rung", "target", "method")]))
stopifnot(nrow(ends) == 2L * cell_count, nrow(intervals) == cell_count,
          !anyDuplicated(ends[c("fit", "rung", "target", "method", "endpoint")]))
manual_status <- character(nrow(ends))
maximum <- 0
for (i in seq_len(nrow(ends))) {
  row <- ends[i, ]
  z <- d[d$fit == row$fit & d$method == row$method & d$target == row$target, ]
  current <- z[z$rung == row$rung, ]
  field <- row$endpoint
  stopifnot(field %in% two, setequal(current$rep, 1:8), nrow(current) == 8L)
  previous <- switch(row$rung, A = NA_character_, B = "A", C = "B")
  prev <- z[z$rung %in% previous, ]
  values <- current[[field]]
  present <- values[is.finite(values)]
  delta <- values - prev[[field]][match(current$rep, prev$rep)]
  delta <- delta[is.finite(delta)]
  se <- unique(current$ordinary_se)
  sd_one <- sd(present)
  change <- if (length(delta)) mean(delta) else NA_real_
  paired_se <- if (length(delta) > 1L) sd(delta) / sqrt(length(delta)) else NA_real_
  expected <- if (length(present) != 8L || (!is.na(previous) && length(delta) != 8L)) {
    "incomplete availability"
  } else if (!is.finite(se) || se <= 0) "ordinary scale unavailable" else if (is.na(previous)) {
    "baseline only"
  } else if (max(sd_one, abs(change)) <= .05 * se) "met" else "above target"
  stopifnot(length(se) == 1L, row$attempted == 8L, row$available == length(present),
            row$paired_n == length(delta), row$status == expected)
  maximum <- max(maximum, error(c(sd_one, change, paired_se, se),
                                unlist(row[c("endpoint_sd", "change", "paired_se", "ordinary_se")])))
  manual_status[i] <- expected
}
stopifnot(maximum < 1e-11)
passed("both log-scale endpoint SDs, paired changes/SEs, individual availability and status", nrow(ends), maximum)
for (i in seq_len(nrow(intervals))) {
  r <- intervals[i, ]
  jj <- ends$fit == r$fit & ends$rung == r$rung & ends$method == r$method & ends$target == r$target
  stopifnot(setequal(ends$endpoint[jj], two), (r$status == "met") == all(manual_status[jj] == "met"))
}
for (id in local_ids) {
  b <- ends$fit == id & ends$rung == "B" & ends$method == "calibrated_ordinary"
  chosen <- if (all(manual_status[b] == "met")) "B" else "C"
  dec <- decisions[decisions$fit == id, ]
  stopifnot(sum(b) == 4L, dec$reporting_rung == chosen, dec$diagnostics_complete,
            all(report$rung[report$fit == id] == chosen), unique(report$rep[report$fit == id]) == 9L,
            identical(final[[id]]$reporting_rung, chosen), all(d$rep[d$fit == id] %in% 1:8))
  expected_rungs <- if (chosen == "C") c("A", "B", "C") else c("A", "B")
  stopifnot(setequal(unique(d$rung[d$fit == id]), expected_rungs))
  at_report <- intervals[intervals$fit == id & intervals$rung == chosen, ]
  rr <- report[report$fit == id, ]
  stopifnot(identical(rr$requested_precision_status, align(rr, at_report, c("target", "method"))$status))
  display <- hr[hr$fit == id, ]
  for (side in c("lower", "upper")) {
    e <- ends[ends$fit == id & ends$rung == chosen & ends$endpoint == paste0(side, "_95_two_sided"), ]
    stopifnot(identical(display[[paste0(side, "_precision_status")]],
                        align(display, e, c("target", "method"))$status))
  }
}
passed("independent refinement and reporting decisions; one reserved chain per fit", 2L)

# Check denominator accounting even when a target loses a parent or a source
# uses a positive-count variance fallback. No root is synthesized for a gap.
all_rows <- rbind(d[c("fit","rung","rep","target","method","usable_roots","outer_draws")],
                  report[c("fit","rung","rep","target","method","usable_roots","outer_draws")])
root_rows <- all_rows[all_rows$method %in% calibrated & is.finite(all_rows$usable_roots), ]
for (i in seq_len(nrow(root_rows))) {
  r <- root_rows[i, ]
  p <- parents[parents$fit == r$fit & parents$rung == r$rung & parents$rep == r$rep &
                 parents$target == r$target & parents$method == r$method, ]
  stopifnot(sum(p$Freq) == r$outer_draws, sum(p$Freq[p$root_status == "finite root"]) == r$usable_roots)
}
passed("all observed parent-source counts and missing-root reasons sum to bank size", nrow(root_rows))

# Read all intended checkpoints through the actual entry point, with a guard
# that makes starting any numerical calculation impossible. The unchanged
# computation fingerprint is computed by the original function environment.
if (!records_only) {
  cached <- new.env(parent = globalenv())
  sys.source("development_experimental/mr_exp_application_precision.R", envir = cached)
  cached$mr_exp_precision_provenance <- mr_exp_precision_provenance
  cached$mr_exp_precision_compute <- function(...) stop("Resume encountered a missing numerical checkpoint.")
  cached$mr_exp_precision_atomic <- function(...) stop("Read-only validation attempted to write a checkpoint.")
  again <- cached$mr_exp_precision_study(fits, groups, 1L, checkpoint, 20261204L, "two-sided")
  chain_keys <- c("fit", "rung", "rep", "target", "method")
  joined <- align(d, again$chains, chain_keys)
  resume_err <- 0
  for (field in limits) resume_err <- max(resume_err, error(d[[field]], joined[[field]]))
  stopifnot(resume_err < 1e-11, identical(again$provenance, pre))
  for (id in local_ids) {
    z <- again$final[[id]]
    stopifnot(identical(z$key, final[[id]]$checkpoint_key),
              identical(z$analysis$intervals, final[[id]]$analysis$intervals),
              identical(z$analysis$calibration$states, final[[id]]$analysis$calibration$states))
  }
  nchains <- nrow(unique(all_rows[c("fit","rung","rep")]))
  passed("read-only checkpoint resume, fixed input/implementation keys and independent final states", nchains, resume_err)
  validation <- do.call(rbind, records)
  tmp <- tempfile(tmpdir = archive)
  write.csv(validation, tmp, row.names = FALSE, na = "")
  stopifnot(file.rename(tmp, file.path(archive, "validation.csv")))
}
print(do.call(rbind, records), row.names = FALSE)
