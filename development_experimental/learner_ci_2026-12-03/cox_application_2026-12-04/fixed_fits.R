# Prepared original analyses are cached once. The published example supplies
# all learner inputs; repository records independently check the selected sets.
cox_application_fits <- function(study) {
  example_dir <- "development_experimental/learner_ci_2026-12-03"
  fixture <- "development_experimental/cox_s4_maxeffcons_pilot_2026-12-03/results/trial_01.rds"
  file_sha <- function(p) digest::digest(file = p, algo = "sha256")
  fingerprint <- function(x) digest::digest(x, algo = "sha256", serializeVersion = 2L)
  if (!file.exists(fixture)) stop("Missing source fixture: ", fixture)
  if (file_sha(fixture) != "309c8eff31dffba77ae90b0f13ecccef104fcd5b1e7d9fe845527a6c368d5f0b")
    stop("The source fixture differs from the published trial.")
  source(file.path(example_dir, "examples.R"), local = TRUE)
  examples <- learner_ci_examples()
  dat <- examples$dina$df.analysis
  stopifnot(identical(dat, examples$grf$df.analysis), nrow(dat) == 180L, !anyDuplicated(dat$id),
            identical(dat$age55, as.integer(dat$age >= 55)), identical(dat$pgr50, as.integer(dat$pgr >= 50)))
  native <- read.csv(file.path(example_dir, "results/configurations.csv"))
  old <- read.csv(file.path(example_dir, "results/intervals.csv"))
  dir.create(file.path(study, "inputs"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(study, "results"), recursive = TRUE, showWarnings = FALSE)
  cal <- list(outer_draws = 96L, inner_draws = 80L, seed = 711L)
  fits <- manifests <- counts <- list()
  for (learner in names(examples)) {
    id <- toupper(learner)
    args <- examples[[learner]]
    path <- file.path(study, "inputs", paste0(id, ".rds"))
    cached <- file.exists(path)
    if (cached) {
      wrapper <- readRDS(path)
    } else {
      # The published Rscript --vanilla example used these RNG kinds.
      getFromNamespace(".fs_preserve_rng", "forestsearch")()
      RNGkind("Mersenne-Twister", "Inversion", "Rejection")
      start <- proc.time()[["elapsed"]]
      wrapper <- do.call(mr_exp_forestsearch_ci, c(args, list(calibration = cal)))
      attr(wrapper, "initial_fit_seconds") <- proc.time()[["elapsed"]] - start
      wrapper$calibration$selector <- NULL
      # Save before verification so a discrepancy can be investigated on the
      # original fit without repeating the stochastic learner calculation.
      mr_exp_precision_atomic(wrapper, path)
    }
    fits[[id]] <- wrapper
    observed <- wrapper$analysis
    clinical <- wrapper$calibration$fit
    members <- wrapper$members
    record <- native[native$example == learner, ]
    ix <- if (learner == "dina") which(dat$age55 == 0L) else which(dat$meno <= 0L & dat$grade <= 2L)
    rule <- paste(observed$sg.harm, collapse = " & ")
    stopifnot(nrow(record) == 1L, identical(rule, record$rule),
              identical(as.integer(members$selected), ix),
              identical(as.integer(members$complement), setdiff(seq_len(nrow(dat)), ix)),
              length(ix) == record$n_selected, length(members$complement) == record$n_complement,
              identical(observed$args_call_all$df.analysis[, names(dat)], dat),
              identical(wrapper$subject_id, as.character(dat$id)),
              identical(wrapper$subject_id, clinical$subject_id),
              identical(rownames(clinical$Psi), wrapper$subject_id),
              isTRUE(clinical$log_scale),
              length(clinical$labels) == record$n_native_mr_candidates,
              identical(unname(wrapper$calibration$bank_sizes), c(128L, 96L, 80L)))
    # Published calibration used explicitly supplied versions of the same
    # three banks. Check estimates and every finite limit after CSV export.
    reference <- old[old$example == learner, ]
    v <- wrapper$intervals
    k <- function(x) paste(x$target, x$method)
    stopifnot(nrow(reference) == 8L, nrow(v) == nrow(reference), setequal(k(v), k(reference)))
    reference <- reference[match(k(v), k(reference)), ]
    cols <- c("estimate", "lower_95", "upper_95", "lower_95_two_sided", "upper_95_two_sided")
    b <- as.matrix(v[cols]); b0 <- as.matrix(reference[cols])
    stopifnot(identical(unname(is.finite(b)), unname(is.finite(b0))),
              identical(v$available, reference$available), identical(v$usable_roots, reference$usable_roots))
    error <- max(abs(b - b0), na.rm = TRUE)
    if (error > 1e-9) stop("Historical estimate/limit mismatch for ", id, ": ", error)
    manifests[[id]] <- data.frame(fit = id, rule, n = nrow(dat), n_selected = length(ix),
      n_complement = length(members$complement), ordered_rows = length(clinical$labels),
      distinct_memberships = length(unique(lapply(clinical$candidates, sort))),
      fit_seed = args$seedit, original_observed_seed = args$mr_inference_args$seed,
      original_calibration_seed = cal$seed, original_fit_seconds = attr(wrapper, "initial_fit_seconds"),
      fixture_sha256 = file_sha(fixture), example_source_sha256 = file_sha(file.path(example_dir, "examples.R")),
      data_sha256 = fingerprint(dat), subject_order_sha256 = fingerprint(clinical$subject_id),
      family_sha256 = fingerprint(clinical$candidates), clinical_sha256 = fingerprint(clinical),
      influence_sha256 = fingerprint(clinical$Psi), resolved_args_sha256 = fingerprint(observed$args_call_all),
      cache_bytes_sha256 = file_sha(path), historical_max_abs_error = error)
    for (target in names(members)) for (arm in 0:1) {
      rows <- members[[target]][dat$treat_sim[members[[target]]] == arm]
      counts[[length(counts) + 1L]] <- data.frame(fit = id, target, treat_sim = arm,
        subjects = length(rows), events = sum(dat$event_sim[rows]))
    }
  }
  tables <- list(fit_manifest = do.call(rbind, manifests), target_arm_counts = do.call(rbind, counts))
  for (name in names(tables)) {
    path <- file.path(study, "results", paste0(name, ".csv"))
    tmp <- tempfile(tmpdir = dirname(path))
    write.csv(tables[[name]], tmp, row.names = FALSE, na = "")
    if (file.exists(path)) {
      fields_match <- identical(file_sha(tmp), file_sha(path))
      unlink(tmp)
      if (!fields_match) stop("Existing fit record differs: ", path)
    } else if (!file.rename(tmp, path)) stop("Could not save ", path)
  }
  fits
}
