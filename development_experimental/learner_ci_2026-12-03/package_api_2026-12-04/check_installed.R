# From an empty directory outside the checkout, using a fresh Rscript --vanilla:
# Rscript --vanilla /path/to/check_installed.R ISOLATED_LIBRARY INPUT_STUDIES OUTPUT
# INPUT_STUDIES holds the learner_ci_2026-12-03 saved fits and result tables.
# Optional fourth argument is the scratch directory containing historical checkpoints.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 3:4, !file.exists("DESCRIPTION"), !dir.exists("development_experimental"))
lib <- normalizePath(args[1L])
studies <- normalizePath(args[2L])
output <- normalizePath(args[3L], mustWork = FALSE)
.libPaths(c(lib, .libPaths()))
library(forestsearch)
ns <- asNamespace("forestsearch")
api <- c("mr_exp_forestsearch_ci", "mr_exp_application_precision", "mr_exp_assess_interval", "mr_exp_summary")
stopifnot(all(api %in% getNamespaceExports(ns)), dirname(find.package("forestsearch")) == lib,
          !"pkgload" %in% loadedNamespaces(), !length(list.files(".", all.files = TRUE, no.. = TRUE)))
tbl <- function(p) read.csv(p, na.strings = c("", "NA"), stringsAsFactors = FALSE)
sha <- function(x) digest::digest(x, algo = "sha256", serializeVersion = 2L)
checks <- list()
passed <- function(name, count, err = 0) {
  checks[[length(checks) + 1L]] <<- data.frame(check = name, items = count, maximum_error = err)
}
difference <- function(x, y) {
  x <- as.numeric(as.matrix(x))
  y <- as.numeric(as.matrix(y))
  stopifnot(length(x) == length(y), identical(is.finite(x), is.finite(y)),
            identical(is.na(x), is.na(y)))
  max(c(0, abs(x - y)), na.rm = TRUE)
}
align <- function(a, b, cols) {
  key <- function(x) do.call(paste, c(x[cols], sep = "|"))
  ka <- key(a)
  kb <- key(b)
  stopifnot(!anyDuplicated(ka), !anyDuplicated(kb), setequal(ka, kb))
  b[match(ka, kb), , drop = FALSE]
}
requests <- c("lower", "upper", "two-sided")
fields <- list(lower = "lower_95", upper = "upper_95",
               `two-sided` = c("lower_95_two_sided", "upper_95_two_sided"))
methods <- c("Naive unadjusted" = "Unadjusted", "Original normal MR-IJ" = "MR-IJ normal",
             calibrated_ordinary = "calibrated ordinary", calibrated_ij = "calibrated IJ")
condition <- paste("Inference keeps the fitted learner and realized candidate family fixed",
                   "and replays clinical selection within that family.")
ids <- c("DINA","GRF")
areas <- c(MD = "application_precision_2026-12-04", HR = "cox_application_2026-12-04")
study_file <- function(measure, ...) file.path(studies, areas[[measure]], ...)
get_fits <- function(measure) setNames(lapply(ids, function(id) {
  readRDS(study_file(measure, "inputs", paste0(id, ".rds")))
}), ids)
get_finals <- function(measure) setNames(lapply(ids, function(id) {
  readRDS(study_file(measure, "results", paste0("final_", id, ".rds")))
}), ids)
passed("Fresh installed namespace, four exports, independent working directory", length(api))

# Identical banks to the original Cox integration: the saved native observed
# chain used set.seed(144) and 128 draws. Freeze every subject-aligned input.
cox <- get_fits("HR")
n <- length(cox$DINA$subject_id)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(144L)
observed <- matrix(rnorm(n * 128L), nrow = n)
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(711L)
parent_seed <- parallel::nextRNGSubStream(.Random.seed)
inner_seed <- parallel::nextRNGSubStream(parent_seed)
.Random.seed <- parent_seed
star <- matrix(rnorm(n * 96L), nrow = n)
.Random.seed <- inner_seed
inner <- matrix(rnorm(n * 80L), nrow = n)
controls <- list(observed_bank = observed, star = star, inner = inner)
set.seed(9417L)
caller <- .Random.seed
reference <- tbl(file.path(studies, "results", "intervals.csv"))
recomputed <- list()
cols <- c("estimate", unique(unlist(fields, use.names = FALSE)))
for (id in ids) {
  input <- cox[[id]]
  before <- sha(input)
  ans <- mr_exp_forestsearch_ci(input$analysis, calibration = controls)
  native <- ans$analysis
  stopifnot(identical(before, sha(input)), identical(input$analysis, native),
            identical(input$subject_id, ans$subject_id), identical(input$members, ans$members),
            identical(input$calibration$fit$Psi, ans$calibration$fit$Psi), !ans$native_mr_added,
            identical(.Random.seed, caller))
  ob <- ans$intervals
  ref <- align(ob, reference[reference$example == tolower(id), ], c("target", "method"))
  err <- difference(ob[cols], ref[cols])
  stopifnot(err < 1e-11, identical(ob$available, ref$available),
            identical(ob$usable_roots, ref$usable_roots), identical(ob$reason, ref$reason))
  passed(paste(id, "identical-bank Cox working estimates and four endpoints"), nrow(ob) * length(cols), err)
  for (target in c("selected", "complement")) {
    b <- native$mr_inference
    if (target == "complement") b <- b$complement
    ij <- ob[ob$target == target & ob$method == "Original normal MR-IJ", ]
    se <- b$debiased$se_ij_two_term
    err <- difference(unlist(ij[cols]), c(log(b$debiased$est), log(b$debiased$est) +
      se * qnorm(c(.05,.95,.025,.975))))
    stopifnot(err < 1e-11)
    passed(paste(id, target, "saved MR center and original two-term IJ"), 5L, err)
  }
  # A full-size study resumes archived chains below. Exercise the installed
  # refresh implementation itself on the explicit small reference banks.
  fixed <- ns$mr_exp_precision_prepare(input)
  refreshed <- ns$mr_exp_precision_chain(fixed, observed, star, inner)
  rows <- align(ob, refreshed$intervals, c("target", "method"))
  err <- difference(ob[cols], rows[cols])
  stopifnot(err < 1e-11, identical(ob$available, rows$available),
            identical(ob$usable_roots, rows$usable_roots), isTRUE(refreshed$native_mr_refreshed),
            identical(refreshed$members, input$members), identical(refreshed$subject_id, input$subject_id),
            identical(refreshed$calibration$fit, input$calibration$fit),
            identical(refreshed$analysis$mr_inference$reselection$winner,
                      native$mr_inference$reselection$winner),
            identical(before, sha(input)), identical(.Random.seed, caller))
  passed(paste(id, "explicit observed MR/IJ refresh and both calibrated methods on identical small banks"),
         nrow(rows) * length(cols), err)
  recomputed[[id]] <- ans
}
refusal <- tryCatch(mr_exp_forestsearch_ci(cox$DINA$analysis,
                                           mr_inference_args = list(draws = 2000L)), error = conditionMessage)
stopifnot(is.character(refusal), grepl("saved", refusal, ignore.case = TRUE))
bad <- controls
bad$observed_bank <- -observed
rejected <- mr_exp_forestsearch_ci(cox$DINA$analysis, calibration = bad)
cal <- rejected$intervals$method %in% c("calibrated_ij", "calibrated_ordinary")
stopifnot(identical(rejected$analysis, cox$DINA$analysis), !any(rejected$intervals$available[cal]),
          all(rejected$intervals$available[!cal]), all(nzchar(rejected$intervals$reason[cal])),
          identical(caller, .Random.seed))
passed("Saved native observations immutable, mismatched observed bank rejected for both new CIs", sum(cal))

# Tripwires for all subsequent presentation and reassessment checks. These
# are private to this validation process. Do not instrument functions used
# to create numerical checkpoint keys when testing checkpoint compatibility.
guard <- function(n, where) trace(n, tracer = quote(stop("Inspection attempted numerical work or a write")),
                                   where = where, print = FALSE)
guard("rnorm", asNamespace("stats"))
guard("forestsearch", ns)
guard("mr_exp_precision_atomic", ns)
guard("coxph", asNamespace("survival"))
guard("glm.fit", asNamespace("stats"))
check_summary <- function(s, original, request, measure, fits, assessed) {
  stopifnot(identical(s$requested_interval, request), identical(s$conditioning, condition))
  actual <- s$intervals
  original$method <- unname(methods[original$method])
  keys <- c("method", "target")
  if (length(fits) > 1L) keys <- c("fit", keys)
  ref <- align(actual, original, keys)
  transform <- if (measure == "HR") exp else identity
  native <- vapply(fits, function(z) toupper(z$analysis$subgroup_method), "")
  labels <- vapply(fits, function(z) paste(z$analysis$sg.harm, collapse = " & "), "")
  ii <- match(toupper(actual$learner), native)
  stopifnot(!anyNA(ii), all(actual$measure == measure), identical(actual$selected_rule, unname(labels[ii])),
            all(actual$n_selected == vapply(fits, function(z) length(z$members$selected), 0L)[ii]),
            all(actual$n_complement == vapply(fits, function(z) length(z$members$complement), 0L)[ii]))
  limits <- fields[[request]]
  sides <- sub("_.*", "", limits)
  stopifnot(all(sides %in% names(actual)), !any(setdiff(c("lower","upper"), sides) %in% names(actual)))
  err <- difference(actual$estimate, transform(ref$estimate))
  for (j in seq_along(limits)) err <- max(err, difference(actual[[sides[j]]], transform(ref[[limits[j]]])))
  available <- Reduce(`&`, lapply(ref[limits], is.finite))
  stopifnot(err < 1e-11, identical(actual$requested_available, available))
  if (assessed) {
    stopifnot(identical(actual$requested_available, ref$requested_available),
              identical(actual$precision_status, ref$requested_precision_status))
  } else stopifnot(all(actual$precision_status == "not assessed"))
  err
}
for (id in ids) {
  obj <- recomputed[[id]]
  save <- sha(obj$intervals)
  for (q in requests) {
    s <- mr_exp_summary(obj, requested_interval = q)
    err <- check_summary(s, obj$intervals, q, "HR", cox[id], FALSE)
    passed(paste(id, "calibration-only summary", q), nrow(s$intervals), err)
  }
  invisible(capture.output(print(obj)))
  stopifnot(identical(save, sha(obj$intervals)), identical(summary(obj)$intervals,
                                                           mr_exp_summary(obj)$intervals))
}
s <- mr_exp_summary(rejected)
missing <- !s$intervals$requested_available
stopifnot(sum(missing) == 4L, all(s$intervals$precision_status == "not assessed"),
          all(s$intervals$reason[missing] %in% rejected$intervals$reason[cal]),
          all(is.na(s$intervals$lower[missing])), all(is.na(s$intervals$upper[missing])))
passed("Unavailable calibration retains its original reason and native limits in display", sum(missing))
# Presentation fixture only. Give the same saved values different recorded
# measures to check scale dispatch, preserving a finite zero and a missing side.
demo <- recomputed$DINA
demo$intervals <- demo$intervals[1L, , drop = FALSE]
demo$intervals$lower_95_two_sided <- 0
demo$intervals$upper_95_two_sided <- NA_real_
demo$intervals$reason <- "fixture upper limit unavailable"
for (m in c("RR", "OR", "IRR", "RD", "MD")) {
  ratio <- m %in% c("RR", "OR", "IRR")
  demo$analysis$mr_inference$measure <- m
  demo$analysis$mr_inference$log_scale <- ratio
  t <- mr_exp_summary(demo)$intervals
  stopifnot(t$measure == m, t$lower == as.numeric(ratio), is.na(t$upper),
            t$estimate == if (ratio) exp(demo$intervals$estimate) else demo$intervals$estimate,
            !t$requested_available, t$reason == demo$intervals$reason, t$precision_status == "not assessed")
}
passed("Display-only ratio/additive fixtures with finite zero, missing companion limit and reason", 5L)
precision_results <- list()
for (measure in names(areas)) {
  fits <- get_fits(measure)
  finals <- get_finals(measure)
  d <- tbl(study_file(measure, "results", "chains.csv"))
  reports <- tbl(study_file(measure, "results", "final_intervals.csv"))
  for (id in ids) {
    f <- finals[[id]]
    prior <- if (measure == "HR") "two-sided" else "lower"
    s <- mr_exp_summary(f)
    original <- f$intervals
    if (measure == "MD") {
      original$requested_available <- is.finite(original$lower_95)
      original$requested_precision_status <- original$precision_status
    }
    err <- check_summary(s, original, prior, measure, fits[id], TRUE)
    passed(paste("Archived", measure, id, "reporting object with its original precision assessment"), nrow(s$intervals), err)
  }
  for (q in requests) {
    a <- mr_exp_assess_interval(d, q, reports)
    s <- mr_exp_summary(a, fits = fits)
    err <- check_summary(s, a$final_intervals, q, measure, fits, TRUE)
    stopifnot(identical(summary(a, fits = fits)$intervals, s$intervals), all(a$final_intervals$rep == 9L),
              all(a$decisions$reporting_rung == "C"), identical(a$endpoints, fields[[q]]))
    # Reconcile with the original independent endpoint records when available.
    if (measure == "MD" || q == "two-sided") {
      old <- if (measure == "MD") tbl(study_file(measure, "results", "requested_interval_v01", "endpoints.csv"))
             else tbl(study_file(measure, "results", "endpoint_precision.csv"))
      ep <- a$endpoint_precision
      old <- align(ep, old[old$requested_interval == q, ], c("fit","rung","method","target","endpoint"))
      errors <- difference(ep[c("endpoint_sd","change","paired_se","ordinary_se")],
                           old[c("endpoint_sd","change","paired_se","ordinary_se")])
      stopifnot(errors < 1e-11, identical(ep$status, old$status),
                identical(ep$paired_n, old$paired_n), identical(ep$available, old$available))
      passed(paste("Reassessed", measure, q, "individual endpoint records vs archive"), nrow(ep), errors)
    }
    passed(paste("Reassessed and displayed", measure, q, "reserved reporting intervals"), nrow(s$intervals), err)
    if (measure == "HR" && q == "two-sided") {
      x <- s$intervals
      primary <- x[x$method == "calibrated ordinary", ]
      stopifnot(all(primary$requested_available),
                all(primary$precision_status[primary$fit == "DINA"] == "above target"),
                all(primary$precision_status[primary$fit == "GRF"] == "met"))
      ij <- x[x$method == "calibrated IJ", ]
      stopifnot(identical(ij$precision_status == "met", ij$fit == "GRF" & ij$target == "selected"))
    }
    precision_results[[paste(measure, q)]] <- data.frame(requested_interval = q,
      s$intervals[s$intervals$method %in% c("calibrated ordinary", "calibrated IJ"), ])
  }
}
stopifnot(identical(.Random.seed, caller), !length(list.files(".", all.files = TRUE, no.. = TRUE)))
passed("Read-only inspection and reassessment with RNG, native model and write tripwires", 6L)
untrace("rnorm", where = asNamespace("stats"))
untrace("glm.fit", where = asNamespace("stats"))
untrace("coxph", where = asNamespace("survival"))
untrace("forestsearch", where = ns)
untrace("mr_exp_precision_atomic", where = ns)

# The installed public entry point can verify numerical Cox records against
# their original sources. Guard every potential statistical bank draw and
# checkpoint write. Hash the archive before and after requesting resumption.
if (length(args) == 4L) {
  scratch <- normalizePath(args[4L])
  roots <- c(HR = file.path(scratch, "cox_application_20261204"),
             MD = file.path(scratch, "application_precision_20261204"))
  files <- unlist(lapply(roots, list.files, pattern = "^[0-9]{2}-[0-9a-f]{64}\\.rds$",
                         full.names = TRUE, recursive = TRUE), use.names = FALSE)
  original <- tbl(study_file("MD", "results", "requested_interval_v01", "original_chains.csv"))
  old_files <- file.path(roots[["MD"]], original$fit, original$rung, sprintf("%02d-%s.rds",
                  original$rep, original$original_checkpoint_key))
  stopifnot(length(old_files) == 50L, all(old_files %in% files),
            sum(startsWith(files, roots[["HR"]])) == 50L)
  before <- tools::md5sum(files)
  guard("rnorm", asNamespace("stats"))
  guard("mr_exp_precision_atomic", ns)
  # The explicit public route uses the predeclared ninth reporting stream.
  # Matched files can be read by several workers under the same CPU budget.
  for (i in seq_along(ids)) {
    id <- ids[[i]]
    z <- mr_exp_application_precision(cox[[id]], roots[["HR"]], workers = 16L,
             master_seed = 20261204L, stream_group = i + 2L, requested_interval = "two-sided")
    old <- get_finals("HR")[[id]]
    stopifnot(identical(z$original_fit, cox[[id]]), identical(z$reporting_rung, "C"),
              identical(z$streams[[9L]], old$streams), identical(z$provenance, old$provenance),
              identical(z$final_analysis$analysis$mr_inference, old$analysis$analysis$mr_inference),
              identical(z$final_analysis$intervals, old$analysis$intervals),
              identical(z$requested_interval, old$requested_interval),
              identical(z$endpoint_precision$status, old$precision$status),
              all(z$diagnostic_intervals$rep %in% 1:8), all(z$final_intervals$rep == 9L),
              identical(summary(z)$intervals, mr_exp_summary(old)$intervals),
              !identical(z$assessment_source_sha256, old$assessment_source_sha256))
    passed(paste(id, "public precision entry, exact historical Cox check and reserved reporting stream"), 25L)
  }
  rejected <- function(fit, path, group, label) {
    message <- tryCatch({mr_exp_application_precision(fit, path, workers = 1L, stream_group = group,
                                            requested_interval = "two-sided"); ""}, error = conditionMessage)
    stopifnot(nzchar(message), grepl("checkpoint", message, ignore.case = TRUE),
              !grepl("Inspection attempted numerical work", message))
    passed(label, 1L)
  }
  rejected(cox$DINA, roots[["HR"]], 4L, "Different recorded stream rejected before computation")
  rejected(cox$DINA, file.path(roots[["HR"]], "DINA"), 3L,
           "Per-learner subdirectory rejected to prevent an unintended fresh ladder")
  altered <- cox$DINA
  altered$calibration$fit$Psi[1L,1L] <- altered$calibration$fit$Psi[1L,1L] + 0.125
  rejected(altered, roots[["HR"]], 3L, "Changed fixed influence column rejected before computation")
  rejected(get_fits("MD")$DINA, roots[["MD"]], 1L, "Unverifiable earlier continuous checkpoint schema explicitly rejected")
  stopifnot(identical(before, tools::md5sum(files)), identical(.Random.seed, caller))
  passed("All original Cox and continuous checkpoint files retained byte-for-byte", length(files))
  untrace("rnorm", where = asNamespace("stats"))
  untrace("mr_exp_precision_atomic", where = ns)
}

dir.create(output, recursive = TRUE, showWarnings = FALSE)
write.csv(do.call(rbind, checks), file.path(output, "installed_validation.csv"), row.names = FALSE)
# Keep both display columns in the combined review table. NA identifies the
# side that the caller did not request for a one-sided analysis.
displays <- lapply(precision_results, function(x) {
  for (side in setdiff(c("lower","upper"), names(x))) x[[side]] <- NA_real_
  x[c("requested_interval", "fit", "measure", "target", "method", "estimate",
      "lower", "upper", "requested_available", "precision_status")]
})
write.csv(do.call(rbind, displays), file.path(output, "installed_intervals.csv"), row.names = FALSE)
print(do.call(rbind, checks), row.names = FALSE)
