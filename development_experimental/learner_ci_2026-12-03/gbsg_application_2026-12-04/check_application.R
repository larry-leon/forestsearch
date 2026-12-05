# Verify the saved application; this script never calls an inference function.
# Rscript --vanilla <study>/check_application.R [--records-only]
# The optional mode skips comparison with local numerical checkpoints.
argv <- commandArgs(FALSE)
study <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", argv, value = TRUE))))
root <- normalizePath(file.path(study, "../../.."))
results <- file.path(study, "results")
args <- commandArgs(TRUE)
stopifnot(!length(args) || identical(args, "--records-only"))
lib <- file.path(root, "dev/scratch/package_api_20261204/lib")
if (dir.exists(lib)) .libPaths(c(lib, .libPaths()))
library(forestsearch)
sha <- function(x) digest::digest(x, "sha256", serializeVersion = 2L)
file_sha <- function(x) digest::digest(file = x, algo = "sha256")
err <- function(x, y) {
  x <- as.numeric(x); y <- as.numeric(y)
  stopifnot(length(x) == length(y), identical(is.na(x), is.na(y)),
            identical(x[is.infinite(x)], y[is.infinite(y)]))
  max(c(0, abs(x[is.finite(x)] - y[is.finite(y)])))
}
read_table <- function(path) read.csv(path, na.strings = c("NA", ""), stringsAsFactors = FALSE)
checks <- list()
record <- function(fit, check, items, discrepancy = 0) {
  checks[[length(checks) + 1L]] <<- data.frame(fit, check, items, maximum_absolute_error = discrepancy)
}
# Separate the read-only inspection/validation from publication of small check
# tables. If the same validation was published, preserve its bytes and timestamps.
publish <- function(rows, path) {
  tmp <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(tmp), add = TRUE)
  write.csv(rows, tmp, row.names = FALSE, na = "")
  if (file.exists(path)) stopifnot(identical(file_sha(path), file_sha(tmp)))
  else stopifnot(file.rename(tmp, path))
}
# Rebuild the full analysis frame directly from the article data chunk.
raw <- survival::gbsg
raw <- within(raw, {
  id <- seq_len(nrow(raw))
  time_months <- rfstime / 30.4375
  grade3 <- ifelse(grade == "3", 1, 0)
})
family_vars <- c("age", "meno", "size", "grade3", "nodes", "pgr", "er")
stopifnot(nrow(raw) == 686L, !anyNA(raw), !anyDuplicated(raw$pid), !anyDuplicated(raw$id),
          identical(as.integer(table(raw$hormon, raw$status)), c(235L, 152L, 205L, 94L)))
plan <- readRDS(file.path(results, "preflight.rds"))
stream_table <- read_table(file.path(results, "stream_manifest.csv"))
stopifnot(identical(plan$requested_interval, "two-sided"),
          identical(unname(as.integer(plan$master_seed)), 20261204L),
          all(plan$stream_groups[c("DINA", "GRF")] == c(7L, 8L)),
          identical(as.character(plan$ladder$rung), c("A", "B", "C")),
          identical(as.integer(plan$ladder$observed), c(2000L, 5000L, 10000L)),
          identical(as.integer(plan$ladder$outer), c(500L, 1000L, 4000L)),
          identical(as.integer(plan$ladder$inner), c(500L, 5000L, 10000L)),
          nrow(stream_table) == 54L, !anyDuplicated(stream_table$state))
# Regenerate only RNG states, never a multiplier matrix.
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(20261204L)
first <- .Random.seed
stream_start <- function(group) {
  s <- first
  for (i in seq_len(9L * (group - 1L))) s <- parallel::nextRNGStream(s)
  s
}
fields <- c("estimate", "lower_95", "upper_95", "lower_95_two_sided", "upper_95_two_sided")
two <- tail(fields, 2)
methods <- c("Naive unadjusted" = "Unadjusted", "Original normal MR-IJ" = "MR-IJ normal",
             calibrated_ordinary = "calibrated ordinary", calibrated_ij = "calibrated IJ")
counts <- list()
for (id in c("DINA", "GRF")) {
  path <- file.path(study, "inputs", paste0(id, ".rds"))
  x <- readRDS(path)
  native <- x$analysis
  par <- native$args_call_all
  cf <- x$calibration$fit
  stopifnot(identical(file_sha(path), unname(plan$fit_files_sha256[id])),
            inherits(native, "forestsearch"), identical(x$subject_id, as.character(raw$id)),
            identical(par$df.analysis[, names(raw)], raw),
            identical(par$confounders.name, family_vars), isTRUE(par$is.RCT),
            identical(par$outcome.name, "time_months"), identical(par$event.name, "status"),
            identical(par$treat.name, "hormon"), identical(par$sg_focus, "hr"),
            is.null(par$adjust_covariates), identical(par$subgroup_method, tolower(id)))
  record(id, "full article frame, clinical coding and fixed effect-ranking specification", nrow(raw))
  rule <- native$sg.harm
  selected <- x$members$selected
  # Evaluate the actual selected conjunction on the recorded covariates.
  if (length(selected)) {
    mask <- eval(str2lang(paste(rule, collapse = " & ")), envir = raw, enclos = baseenv())
    stopifnot(identical(which(mask), selected),
              identical(setdiff(seq_len(nrow(raw)), selected), x$members$complement),
              identical(which(native$grp.consistency$sg.harm.id == 1L), selected))
    stopifnot(identical(native$mr_inference$settings$reselection, "maxeff"),
              identical(native$mr_inference$settings$multiplier, "gaussian"),
              identical(native$mr_inference$measure, "HR"), isTRUE(cf$log_scale),
              identical(names(cf$candidates), cf$labels), identical(rownames(cf$Psi), x$subject_id),
              identical(colnames(cf$Psi), c(cf$labels, paste0(cf$labels, "^c"))),
              identical(cf$candidates[[native$mr_inference$selected_index]], selected))
  }
  target_sets <- list(selected = selected, complement = setdiff(seq_len(nrow(raw)), selected))
  for (target in names(target_sets)) for (arm in 0:1) {
    rows <- target_sets[[target]]
    idx <- rows[raw$hormon[rows] == arm]
    counts[[length(counts) + 1L]] <- data.frame(learner = id, target, hormon = arm,
                                               subjects = length(idx), events = sum(raw$status[idx]))
  }
  record(id, "rule, induced partition and treatment-arm subject/event counts", 4L)
  s <- stream_start(plan$stream_groups[[id]])
  for (i in seq_len(9L)) {
    star <- parallel::nextRNGSubStream(s)
    streams <- list(observed = s, star = star, inner = parallel::nextRNGSubStream(star))
    stopifnot(identical(streams, plan$streams[[id]][[i]]))
    st <- stream_table[stream_table$fit == id & stream_table$rep == i, ]
    stopifnot(identical(st$state[match(names(streams), st$component)],
                        unname(vapply(streams, paste, "", collapse = " "))))
    s <- parallel::nextRNGStream(s)
  }
  record(id, "independently regenerated diagnostic and reserved stream states", 27L)
  subdir <- file.path(results, id)
  prec_path <- file.path(subdir, "precision.rds")
  display <- read_table(file.path(subdir, "hr_intervals.csv"))
  if (!file.exists(prec_path)) {
    # A retained unsupported outcome needs documented nonavailability.
    run <- read_table(file.path(subdir, "run.csv"))
    stopifnot(any(!display$requested_available), any(!is.na(run$reason) & nzchar(run$reason)))
    record(id, "documented observed outcome with unavailable target or method", nrow(display))
    next
  }
  p <- readRDS(prec_path)
  log <- p$final_intervals
  f <- p$final_analysis
  d <- p$diagnostic_intervals
  ends <- p$endpoint_precision
  parents <- p$parent_counts
  stopifnot(identical(sha(p$original_fit), sha(x)), identical(f$members, x$members),
            identical(f$subject_id, x$subject_id), identical(f$calibration$fit, cf),
            identical(native$sg.harm, f$analysis$sg.harm),
            identical(native$grp.consistency$out_sg$candidates, f$analysis$grp.consistency$out_sg$candidates),
            identical(native[[paste0(tolower(id), "_res")]], f$analysis[[paste0(tolower(id), "_res")]]),
            identical(p$streams, plan$streams[[id]]), identical(p$streams[[9]], f$calibration$bank_streams),
            identical(p$requested_interval, "two-sided"), all(log$rep == 9L),
            all(log$rung == p$reporting_rung), all(d$rep %in% 1:8))
  record(id, "fixed fit, subject order, native rule, coefficients, influences and ordered memberships", length(cf$candidates))
  sizes <- unique(rbind(d[c("rung", "observed_draws", "outer_draws", "inner_draws")],
                        log[c("rung", "observed_draws", "outer_draws", "inner_draws")]))
  bank_rows <- match(sizes$rung, plan$ladder$rung)
  stopifnot(!anyNA(bank_rows), !anyDuplicated(sizes$rung),
            all(sizes$observed_draws == plan$ladder$observed[bank_rows]),
            all(sizes$outer_draws == plan$ladder$outer[bank_rows]),
            all(sizes$inner_draws == plan$ladder$inner[bank_rows]))
  # Each log row must match its independent reporting object and saved clinical-scale display.
  log_csv <- read_table(file.path(subdir, "log_intervals.csv"))
  keys <- function(df, method = df$method) paste(df$target, method)
  kk <- keys(log)
  display <- display[match(keys(log, unname(methods[log$method])), keys(display)), ]
  log_csv <- log_csv[match(kk, keys(log_csv)), ]
  original <- f$intervals[match(kk, keys(f$intervals)), ]
  stopifnot(!anyNA(display$target), identical(as.character(display$measure), rep("HR", nrow(log))),
            identical(display$requested_available, is.finite(log[[two[1]]]) & is.finite(log[[two[2]]])),
            identical(display$precision_status, log$requested_precision_status),
            identical(as.character(display$reason[!display$requested_available]),
                      as.character(original$reason[!display$requested_available])))
  max_log <- max(vapply(fields, function(col) max(err(log[[col]], log_csv[[col]]),
                                                   err(log[[col]], original[[col]])), 0.0))
  max_hr <- max(err(exp(log$estimate), display$estimate), err(exp(log[[two[1]]]), display$lower),
                err(exp(log[[two[2]]]), display$upper))
  winner <- f$analysis$mr_inference$selected_index
  for (target in c("selected", "complement")) {
    ci <- log[log$target == target, ]
    selected_target <- target == "selected"
    native_target <- f$analysis$mr_inference
    if (!selected_target) native_target <- native_target$complement
    beta <- if (selected_target) cf$beta_sub[winner] else cf$beta_comp[winner]
    naive <- ci$method == "Naive unadjusted"
    max_log <- max(max_log, err(ci$estimate[naive], beta),
                   err(ci$estimate[!naive], rep(log(native_target$debiased$est), sum(!naive))))
  }
  stopifnot(max_log < 1e-11, max_hr < 1e-10)
  record(id, "reserved working coefficients and all one- and two-sided limits", length(kk)*5L, max_log)
  record(id, "displayed HR estimates and two-sided limits; availability independent from precision", length(kk)*3L, max_hr)

  # Summary precision and refinement are reconstructed from individual chain rows.
  max_err <- 0
  for (i in seq_len(nrow(ends))) {
    e <- ends[i, ]
    g <- d[d$target == e$target & d$method == e$method, ]
    z <- g[g$rung == e$rung, ]
    stopifnot(nrow(z) == 8L, setequal(z$rep, 1:8), e$endpoint %in% two)
    prev <- g[g$rung %in% switch(e$rung, A = NA_character_, B = "A", C = "B"), ]
    vals <- z[[e$endpoint]]
    delta <- vals - prev[[e$endpoint]][match(z$rep, prev$rep)]
    delta <- delta[is.finite(delta)]
    vals <- vals[is.finite(vals)]
    ns <- sqrt(colSums(cf$Psi^2))
    index <- native$mr_inference$selected_index + if (e$target == "selected") 0 else length(cf$candidates)
    se <- unname(ns[index])
    se_delta <- if (length(delta) > 1L) sd(delta) / sqrt(length(delta)) else NA_real_
    change <- if (length(delta)) mean(delta) else NA_real_
    status <- if (length(vals) != 8L || (e$rung != "A" && length(delta) != 8L)) {
      "incomplete availability"
    } else if (!is.finite(se) || se <= 0) "ordinary scale unavailable" else if (e$rung == "A") {
      "baseline only"
    } else if (max(sd(vals), abs(change)) <= .05 * se) "met" else "above target"
    stopifnot(e$status == status, e$paired_n == length(delta), e$available == length(vals))
    max_err <- max(max_err, err(c(e$ordinary_se, e$endpoint_sd, e$change, e$paired_se),
                                c(se, sd(vals), change, se_delta)))
  }
  b <- ends[ends$rung == "B" & ends$method == "calibrated_ordinary", ]
  chosen <- if (all(b$status == "met")) "B" else "C"
  stopifnot(nrow(b) == 4L, identical(chosen, p$reporting_rung), max_err < 1e-10)
  record(id, "two-sided working-scale precision diagnostics and reporting-rung decision", nrow(ends), max_err)
  # Target-specific parent/inner denominators and scale-source accounting.
  dims <- c("rep", "rung", "target", "method", "outer_draws", "usable_roots")
  all_rows <- rbind(d[dims], log[dims])
  all_rows <- all_rows[all_rows$method %in% c("calibrated_ordinary","calibrated_ij") &
                       is.finite(all_rows$usable_roots), ]
  for (i in seq_len(nrow(all_rows))) {
    r <- all_rows[i, ]
    g <- parents[parents$rep == r$rep & parents$rung == r$rung & parents$target == r$target &
                 parents$method == r$method, ]
    stopifnot(sum(g$Freq) == r$outer_draws, sum(g$Freq[g$root_status == "finite root"]) == r$usable_roots)
  }
  st <- f$calibration$states
  h <- st$selected_index
  norms <- sqrt(colSums(cf$Psi^2))
  for (target in c("selected", "complement")) {
    suffix <- if (target == "selected") "sub" else "comp"
    clinical <- cf[[paste0("beta_", suffix)]]
    scale <- if (target == "selected") norms[h] else norms[length(clinical) + h]
    roots <- list(calibrated_ordinary = (st[[paste0("mr_", suffix)]] - clinical[h]) / scale,
                  calibrated_ij = st[[paste0("T_", suffix)]])
    observed <- f$analysis$mr_inference
    if (target == "complement") observed <- observed$complement
    ci <- f$calibration$intervals
    summary_row <- log[log$target == target, ][1L, ]
    n_inner <- st[[paste0("n_inner_", suffix)]]
    valid_inner <- n_inner[is.finite(n_inner)]
    stopifnot(summary_row$parents_without_inner_count == sum(!is.finite(n_inner)),
              identical(summary_row$observed_ij_source, f$calibration$observed[[paste0("ij_", suffix, "_source")]]))
    if (length(valid_inner)) {
      stopifnot(summary_row$inner_min == min(valid_inner), summary_row$inner_median == median(valid_inner),
                summary_row$inner_max == max(valid_inner))
    }
    for (method in names(roots)) {
      r <- ci[ci$target == target & ci$method == method, ]
      g <- parents[parents$rep == 9L & parents$target == target & parents$method == method, ]
      if (!is.finite(r$usable_roots)) next
      finite <- is.finite(roots[[method]])
      sources <- st[[paste0("ij_", suffix, "_source")]]
      sources[is.na(sources)] <- "unavailable"
      stopifnot(sum(finite) == r$usable_roots, r$observed_usable == observed$debiased$ij_draws)
      for (src in unique(sources)) {
        ix <- g$parent_ij_source == src
        stopifnot(sum(g$Freq[ix]) == sum(sources == src),
                  sum(g$Freq[ix & g$root_status == "finite root"]) == sum(finite & sources == src))
      }
      stopifnot(sum(g$Freq[g$root_status == "no parent selection"]) == sum(is.na(h)))
    }
  }
  record(id, "usable parent denominators, reporting roots, observed count and parent IJ sources", nrow(all_rows))
  if (!length(args)) {
    path <- file.path(root, "dev/scratch/gbsg_application_20261204/checkpoints", id, "analysis", chosen)
    path <- list.files(path, pattern = "^09-[[:xdigit:]]{64}\\.rds$", full.names = TRUE)
    stopifnot(length(path) == 1L)
    nine <- readRDS(path)
    stopifnot(identical(nine$analysis$intervals, f$intervals),
              identical(nine$analysis$calibration$states, f$calibration$states),
              identical(nine$analysis$calibration$bank_streams, streams))
    record(id, "independent reserved chain 9 intervals and parent states vs disk checkpoint", 1L)
  }
}
# Execute the driver's real inspection branch in a clean scope. Only base
# functions and CSV reads are available; any attempt to load inference or
# publish data is intercepted. The local quit signals a normal CLI exit.
verify_inspect <- function() {
  old <- setwd(root)
  on.exit(setwd(old), add = TRUE)
  context <- new.env(parent = baseenv())
  context$commandArgs <- function(...) "inspect"
  paths <- character()
  context$read.csv <- function(file, ...) {
    paths <<- c(paths, normalizePath(file))
    utils::read.csv(file, ...)
  }
  for (name in c("library", "require", "loadNamespace", "saveRDS", "readRDS",
                 "write.csv", "dir.create", "source", "mr_exp_application_precision",
                 "mr_exp_forestsearch_ci", "file.rename"))
    assign(name, function(...) stop("Inspect attempted a non-display operation."), context)
  context$quit <- function(save, status) {
    stopifnot(identical(save, "no"), status == 0L)
    stop(structure(list(message = "Inspect exited successfully", call = NULL),
                   class = c("gbsg_inspection_exit","error","condition")))
  }
  rng <- .Random.seed
  output <- capture.output(suppressMessages(tryCatch({
    sys.source(file.path(study, "application.R"), envir = context)
    stop("Inspect continued beyond its reporting branch")
  }, gbsg_inspection_exit = function(e) TRUE)))
  expected <- file.path(results, rep(c("DINA","GRF"), each = 3),
                        paste0(rep(c("run","decisions","hr_intervals"), 2), ".csv"))
  stopifnot(identical(paths, normalizePath(expected)), identical(rng, .Random.seed),
            length(output) > 0L)
  length(expected)
}
record("both", "inspection only opened the six completed CSVs with fitting and writes disabled",
       verify_inspect())
counts <- do.call(rbind, counts)
publish(counts, file.path(results, "verified_arm_counts.csv"))
if (!length(args)) publish(do.call(rbind, checks), file.path(results, "validation.csv"))
print(counts, row.names = FALSE)
print(do.call(rbind, checks), row.names = FALSE)
