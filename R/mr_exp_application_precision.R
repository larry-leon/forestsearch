mr_exp_precision_ladder <- function() {
  data.frame(rung = c("A", "B", "C"), observed = c(2000L, 5000L, 10000L),
             outer = c(500L, 1000L, 4000L), inner = c(500L, 5000L, 10000L))
}

mr_exp_precision_streams <- function(master_seed = 20261204L, stream_group = 1L) {
  stopifnot(length(master_seed) == 1L, is.finite(master_seed),
            length(stream_group) == 1L, is.finite(stream_group),
            stream_group >= 1L, stream_group == as.integer(stream_group))
  getFromNamespace(".fs_preserve_rng", "forestsearch")()
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(master_seed)
  stream <- .Random.seed
  for (i in seq_len(9L * (stream_group - 1L))) stream <- parallel::nextRNGStream(stream)
  out <- vector("list", 9L)
  for (i in seq_along(out)) {
    star <- parallel::nextRNGSubStream(stream)
    out[[i]] <- list(observed = stream, star = star, inner = parallel::nextRNGSubStream(star))
    stream <- parallel::nextRNGStream(stream)
  }
  out
}

mr_exp_precision_banks <- function(subject_id, sizes, streams) {
  stopifnot(length(subject_id) > 0L, !anyNA(subject_id), !anyDuplicated(subject_id),
            identical(names(streams), c("observed", "star", "inner")))
  sizes <- unlist(sizes[c("observed", "outer", "inner")], use.names = FALSE)
  stopifnot(length(sizes) == 3L, all(is.finite(sizes)), all(sizes == as.integer(sizes)),
            all(sizes >= c(2L, 20L, 2L)))
  getFromNamespace(".fs_preserve_rng", "forestsearch")()
  Map(function(state, size) {
    assign(".Random.seed", state, envir = .GlobalEnv)
    matrix(stats::rnorm(length(subject_id) * as.double(size)), nrow = length(subject_id),
           dimnames = list(as.character(subject_id), NULL))
  }, streams, sizes)
}

# Include both clinical data and the ordered influence columns in the key.
# A checkpoint from another selection, implementation or RNG plan is rejected.
mr_exp_precision_provenance <- function(fixed) {
  options <- fixed$original_fit$args_call_all
  hash <- function(x) digest::digest(x, algo = "sha256", serializeVersion = 2L)
  # Keep the numerical checkpoint key independent of the requested interval and
  # its postprocessing. The saved assessment reports its own full source hash.
  numerical <- lapply(list(mr_exp_precision_banks, mr_exp_precision_compute,
                           mr_exp_precision_records), utils::removeSource)
  list(numerical_code_sha256 = hash(lapply(numerical, function(f) list(formals(f), body(f)))),
       clinical_sha256 = hash(fixed$clinical), subject_sha256 = hash(fixed$subject_id),
       analysis_sha256 = hash(list(options, fixed$original_fit$grp.consistency$out_sg$candidates,
                                  fixed$context, fixed$original_fit$mr_inference$settings)),
       source_sha256 = mr_exp_precision_source_identity(),
       R = R.version.string, forestsearch = as.character(utils::packageVersion("forestsearch")),
       BLAS = unname(extSoftVersion()["BLAS"]))
}

mr_exp_precision_records <- function(analysis, fixed, sizes) {
  intervals <- analysis$intervals
  observed <- analysis$calibration$observed
  states <- analysis$calibration$states
  h <- analysis$analysis$mr_inference$selected_index
  G <- length(fixed$clinical$labels)
  norms <- sqrt(colSums(fixed$clinical$Psi^2))
  pick <- function(value, default) if (length(value) == 1L) unname(value) else default
  for (target in c("selected", "complement")) {
    rows <- intervals$target == target
    suffix <- if (target == "selected") "sub" else "comp"
    mr <- analysis$analysis$mr_inference
    block <- if (target == "selected") mr else mr$complement
    ix <- h + if (target == "selected") 0L else G
    intervals$ordinary_se[rows] <- pick(norms[ix], NA_real_)
    intervals$observed_usable[rows] <- pick(block$debiased$ij_draws,
                                             pick(observed[[paste0("n_inner_", suffix)]], NA_integer_))
    intervals$selection_bias[rows] <- pick(block$selection_bias, NA_real_)
    intervals$fixed_bias[rows] <- pick(block$fixed_bias, NA_real_)
    intervals$observed_ij_se[rows] <- pick(observed[[paste0("ij_", suffix, "_se")]], NA_real_)
    intervals$observed_ij_source[rows] <- pick(observed[[paste0("ij_", suffix, "_source")]],
                                                pick(block$debiased$ij_source, NA_character_))
    usable <- states[[paste0("n_inner_", suffix)]]
    counts <- usable[is.finite(usable)]
    intervals$inner_min[rows] <- if (length(counts)) min(counts) else NA_integer_
    intervals$inner_median[rows] <- if (length(counts)) stats::median(counts) else NA_real_
    intervals$inner_max[rows] <- if (length(counts)) max(counts) else NA_integer_
    intervals$parents_without_inner_count[rows] <- if (length(usable)) sum(!is.finite(usable)) else NA_integer_
  }
  intervals$observed_draws <- sizes$observed
  intervals$outer_draws <- sizes$outer
  intervals$inner_draws <- sizes$inner
  intervals$lower_available <- is.finite(intervals$lower_95)
  intervals
}

mr_exp_precision_summary <- function(chains, endpoint = "lower_95") {
  endpoint <- match.arg(endpoint, c("lower_95", "upper_95", "lower_95_two_sided", "upper_95_two_sided"))
  keys <- c("fit", "rung", "target", "method")
  groups <- split(chains, interaction(chains[keys], drop = TRUE))
  do.call(rbind, unname(lapply(groups, function(g) {
    g <- g[order(g$rep), ]
    stopifnot(is.numeric(g$rep), identical(as.double(g$rep), as.double(seq_len(8L))))
    ok <- is.finite(g[[endpoint]])
    y <- g[[endpoint]][ok]
    se <- unique(g$ordinary_se)
    stopifnot(length(se) == 1L)
    previous <- switch(as.character(g$rung[1L]), A = NA_character_, B = "A", C = "B")
    delta <- numeric()
    if (!is.na(previous)) {
      p <- chains[chains$fit == g$fit[1L] & chains$rung == previous &
                    chains$target == g$target[1L] & chains$method == g$method[1L], ]
      delta <- g[[endpoint]] - p[[endpoint]][match(g$rep, p$rep)]
      delta <- delta[is.finite(delta)]
    }
    change <- if (length(delta)) mean(delta) else NA_real_
    endpoint_sd <- stats::sd(y)
    status <- if (length(y) < 8L || (!is.na(previous) && length(delta) < 8L)) {
      "incomplete availability"
    } else if (!is.finite(se) || se <= 0) {
      "ordinary scale unavailable"
    } else if (is.na(previous)) {
      "baseline only"
    } else if (endpoint_sd <= 0.05 * se && abs(change) <= 0.05 * se) {
      "met"
    } else "above target"
    data.frame(g[1L, keys], attempted = nrow(g), available = length(y), ordinary_se = se,
               endpoint_mean = if (length(y)) mean(y) else NA_real_, endpoint_sd = endpoint_sd,
               endpoint_min = if (length(y)) min(y) else NA_real_,
               endpoint_max = if (length(y)) max(y) else NA_real_,
               sd_ratio = endpoint_sd / se, previous = previous, paired_n = length(delta),
               change = change, paired_se = stats::sd(delta) / sqrt(length(delta)),
               change_ratio = change / se, status = status, row.names = NULL)
  })))
}

mr_exp_precision_endpoints <- function(requested_interval = "lower") {
  choices <- c("lower", "upper", "two-sided")
  if (!is.character(requested_interval) || length(requested_interval) != 1L ||
      is.na(requested_interval) || !requested_interval %in% choices)
    stop("requested_interval must be one of: ", paste(choices, collapse = ", "), call. = FALSE)
  switch(as.character(requested_interval), lower = "lower_95", upper = "upper_95",
         `two-sided` = c("lower_95_two_sided", "upper_95_two_sided"))
}

# Pure postprocessing. Supply one row per fit/rung/diagnostic repetition/
# target/method (including NA endpoints). The optional reporting rows are
# kept separate until the decision is final and must come from repetition 9.
mr_exp_assess_interval <- function(chains, requested_interval = "lower", final_intervals = NULL) {
  endpoints <- mr_exp_precision_endpoints(requested_interval)
  keys <- c("fit", "rung", "target", "method")
  required <- c(keys, "rep", "ordinary_se", endpoints)
  stopifnot(is.data.frame(chains), nrow(chains) > 0L, all(required %in% names(chains)),
            !anyNA(chains[c(keys, "rep")]), all(chains$rung %in% c("A", "B", "C")))
  check_fixed_se <- function(rows) {
    scales <- split(rows$ordinary_se, interaction(rows[c("fit", "target")], drop = TRUE))
    for (key in names(scales)) {
      values <- scales[[key]]
      values <- values[is.finite(values)]
      # Allow decimal export/round-trip noise between CSV and native RDS.
      if (length(values) && diff(range(values)) > 1e-12 * max(abs(values)))
        stop("Inconsistent fixed ordinary SE for ", key, call. = FALSE)
    }
  }
  check_fixed_se(chains)
  for (fit in unique(as.character(chains$fit))) {
    layout <- unique(chains[chains$fit == fit, c("rung", "target", "method")])
    reference <- layout[layout$rung == "A", c("target", "method"), drop = FALSE]
    if (!all(c("A", "B") %in% layout$rung) ||
        !setequal(reference$target[reference$method == "calibrated_ordinary"],
                  c("selected", "complement")))
      stop("Rungs A and B with both calibrated ordinary targets are required for ", fit)
    for (rung in unique(layout$rung)) {
      current <- layout[layout$rung == rung, names(reference), drop = FALSE]
      if (nrow(merge(reference, current, by = names(reference))) != nrow(reference) ||
          nrow(current) != nrow(reference))
        stop("Incomplete target/method records for ", fit, " at rung ", rung)
    }
  }
  summaries <- lapply(endpoints, function(ep) {
    data.frame(mr_exp_precision_summary(chains, ep), requested_interval, endpoint = ep)
  })
  endpoint_precision <- do.call(rbind, summaries)
  interval <- summaries[[1L]][c(keys, "requested_interval", "attempted", "available",
                                 "paired_n", "status")]
  interval$unmet_endpoints <- ""
  # The underlying summaries use the same grouping and order for every field.
  # Count intersections by repetition ID when either side has missing values.
  groups <- unname(split(chains, interaction(chains[keys], drop = TRUE)))
  priority <- c("incomplete availability", "ordinary scale unavailable", "baseline only",
                "above target", "met")
  for (i in seq_along(groups)) {
    g <- groups[[i]]
    statuses <- vapply(summaries, function(d) d$status[i], character(1))
    interval$status[i] <- priority[match(TRUE, priority %in% statuses)]
    interval$unmet_endpoints[i] <- paste(endpoints[statuses != "met"], collapse = ", ")
    if (length(endpoints) == 2L) {
      interval$available[i] <- sum(is.finite(g[[endpoints[1L]]]) & is.finite(g[[endpoints[2L]]]))
      previous <- summaries[[1L]]$previous[i]
      if (!is.na(previous)) {
        prior <- chains[chains$fit == g$fit[1L] & chains$rung == previous &
                          chains$target == g$target[1L] & chains$method == g$method[1L], ]
        index <- match(g$rep, prior$rep)
        complete <- lapply(endpoints, function(ep) is.finite(g[[ep]] - prior[[ep]][index]))
        interval$paired_n[i] <- sum(complete[[1L]] & complete[[2L]])
      }
    }
  }

  decisions <- do.call(rbind, lapply(unique(as.character(chains$fit)), function(fit) {
    ordinary <- interval[interval$fit == fit & interval$method == "calibrated_ordinary", ]
    b <- ordinary[ordinary$rung == "B", ]
    rung <- if (all(b$status == "met")) "B" else "C"
    result <- ordinary[ordinary$rung == rung, ]
    failed <- b[b$status != "met", , drop = FALSE]
    reason <- if (rung == "B") "Both calibrated ordinary targets met every required endpoint at B." else
      paste0("C required at B for ", paste(paste0(failed$target, " (", failed$unmet_endpoints, ")"),
                                           collapse = "; "), ".")
    complete <- nrow(result) == 2L
    status <- if (!complete) "diagnostics required" else if (all(result$status == "met")) "met" else
      "ceiling reached with unmet precision"
    data.frame(fit, requested_interval, reporting_rung = rung, reason, status,
               diagnostics_complete = complete, reporting_result = "not supplied")
  }))

  final <- final_intervals
  if (!is.null(final)) {
    stopifnot(is.data.frame(final), all(c(keys, "rep", endpoints) %in% names(final)),
              !anyNA(final[c(keys, "rep")]), all(final$rep == 9L), !anyDuplicated(final[keys]))
    dec <- match(final$fit, decisions$fit)
    keep <- !is.na(dec) & final$rung == decisions$reporting_rung[dec] &
      decisions$diagnostics_complete[dec]
    final <- final[keep, , drop = FALSE]
    if ("ordinary_se" %in% names(final)) {
      scale_cols <- c("fit", "target", "ordinary_se")
      check_fixed_se(rbind(chains[scale_cols], final[scale_cols]))
    }
    for (i in seq_len(nrow(decisions))) {
      d <- decisions[i, ]
      rows <- interval[interval$fit == d$fit & interval$rung == d$reporting_rung, keys]
      present <- final[final$fit == d$fit, keys, drop = FALSE]
      if (nrow(present) && (nrow(present) != nrow(rows) || nrow(merge(rows, present, by = keys)) != nrow(rows)))
        stop("Incomplete reporting target/method records for ", d$fit)
      decisions$reporting_result[i] <- if (nrow(present)) "matching reporting chain" else
        if (d$diagnostics_complete) "no matching reporting chain" else "diagnostics required"
    }
    # Join only annotation columns, preserving row order and the native fields.
    idx <- merge(data.frame(final[keys], row = seq_len(nrow(final))),
                 interval[c(keys, "status")], by = keys, sort = FALSE)
    final$requested_interval <- rep(requested_interval, nrow(final))
    final$requested_available <- Reduce(`&`, lapply(final[endpoints], is.finite))
    final$requested_precision_status <- idx$status[order(idx$row)]
    final$precision_status <- final$requested_precision_status
    unavailable <- switch(requested_interval, lower = "final lower bound unavailable",
                          upper = "final upper bound unavailable", `two-sided` = "final two-sided interval unavailable")
    final$precision_status[!final$requested_available] <- unavailable
  }
  structure(list(requested_interval = requested_interval, endpoints = endpoints,
       endpoint_precision = endpoint_precision, interval_assessment = interval,
       decisions = decisions, final_intervals = final,
       assessment_source_sha256 = mr_exp_assessment_identity()), class = "mr_exp_assessment")
}

# Evaluate one numerical chain. Assessment routines only read its returned rows.
mr_exp_precision_compute <- function(fixed, sizes, seed, fit, rung, rep) {
  start <- proc.time()[["elapsed"]]
  banks <- mr_exp_precision_banks(fixed$subject_id, sizes, seed)
  result <- do.call(mr_exp_precision_chain, c(list(fixed = fixed, streams = seed), banks))
  # The selector can be reconstructed from the retained native fit and controls.
  result$calibration$selector <- NULL
  result$calibration$bank_streams <- seed
  result$calibration$bank_origins <- c(observed = "stream start", outer = "first substream",
                                       inner = "second substream, shared between parents")
  intervals <- mr_exp_precision_records(result, fixed, sizes)
  meta <- data.frame(fit, rung, rep, elapsed = proc.time()[["elapsed"]] - start)
  decorate <- function(rows) {
    if (is.null(rows) || !nrow(rows)) return(NULL)
    cbind(meta[rep.int(1L, nrow(rows)), , drop = FALSE], rows, row.names = NULL)
  }
  saved <- list(intervals = decorate(intervals),
                parents = decorate(result$calibration$parent_counts))
  if (rep == 9L) saved$analysis <- result
  saved
}

mr_exp_precision_atomic <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = ".precision-", tmpdir = dirname(path))
  on.exit(unlink(tmp))
  saveRDS(object, tmp)
  if (!file.rename(tmp, path)) stop("Cannot publish ", path)
}

# Pool chains across fits when available. 'workers' is a shared maximum for
# the current stage, with one BLAS thread per process (set before starting R).
mr_exp_precision_study <- function(fits, stream_groups, workers, checkpoint_dir,
                                   master_seed = 20261204L, requested_interval = "lower") {
  mr_exp_precision_endpoints(requested_interval)
  stopifnot(is.list(fits), length(fits) > 0L, !is.null(names(fits)), !anyDuplicated(names(fits)),
            all(grepl("^[A-Za-z0-9_-]+$", names(fits))),
            length(workers) == 1L, is.finite(workers), workers >= 1L,
            workers == as.integer(workers), !anyDuplicated(stream_groups),
            identical(names(fits), names(stream_groups)))
  ladder <- mr_exp_precision_ladder()
  fixed <- lapply(fits, mr_exp_precision_prepare)
  provenance <- lapply(fixed, mr_exp_precision_provenance)
  streams <- lapply(stream_groups, function(group) mr_exp_precision_streams(master_seed, group))

  slot <- function(fit, rung, rep) {
    sizes <- ladder[match(rung, ladder$rung), , drop = FALSE]
    seed <- streams[[fit]][[rep]]
    signature <- list(provenance = provenance[[fit]], sizes = sizes, streams = seed, rep = rep)
    key <- digest::digest(signature, algo = "sha256", serializeVersion = 2L)
    list(key = key, path = file.path(checkpoint_dir, fit, rung, sprintf("%02d-%s.rds", rep, key)),
         sizes = sizes, seed = seed)
  }
  # Check even the optional C and reserved reporting slots before starting A.
  # A changed fit, runtime, RNG assignment or implementation must never turn a
  # historical-directory lookup into an unrequested fresh ladder.
  for (fit in names(fits)) {
    prior <- list.files(file.path(checkpoint_dir, fit), pattern = "\\.rds$", recursive = TRUE)
    for (item in prior) {
      rung <- dirname(item)
      rep <- suppressWarnings(as.integer(substr(basename(item), 1L, 2L)))
      if (!rung %in% ladder$rung || is.na(rep) || !rep %in% 1:9)
        stop("Unrecognized precision checkpoint: ", file.path(checkpoint_dir, fit, item), call. = FALSE)
      expected <- slot(fit, rung, rep)
      if (!identical(basename(expected$path), basename(item)))
        stop("Incompatible precision checkpoint for ", fit, "/", rung, "/", rep,
             ": fitted data, numerical implementation/runtime, bank sizes or streams differ. ",
             "Existing file preserved: ", file.path(checkpoint_dir, fit, item),
             ". Inspect historical records with mr_exp_assess_interval().", call. = FALSE)
      if (!identical(readRDS(expected$path)$key, expected$key))
        stop("Inconsistent checkpoint ", expected$path, call. = FALSE)
    }
  }

  run_chain <- function(fit, rung, rep) {
    spec <- slot(fit, rung, rep)
    key <- spec$key
    path <- spec$path
    if (file.exists(path)) {
      saved <- readRDS(path)
      if (!identical(saved$key, key)) stop("Inconsistent checkpoint ", path)
      return(saved)
    }
    saved <- mr_exp_precision_compute(fixed[[fit]], spec$sizes, spec$seed, fit, rung, rep)
    saved$key <- key
    mr_exp_precision_atomic(saved, path)
    saved
  }
  stage <- function(design) {
    if (!nrow(design)) return(list())
    res <- parallel::mclapply(seq_len(nrow(design)), function(i)
      run_chain(design$fit[i], design$rung[i], design$rep[i]),
      mc.cores = min(as.integer(workers), nrow(design)), mc.set.seed = FALSE,
      mc.preschedule = FALSE)
    bad <- vapply(res, function(x) is.null(x) || inherits(x, "try-error"), logical(1))
    if (any(bad)) stop("Chain failed; successful checkpoints are reusable. ",
                       paste(capture.output(print(design[bad, , drop = FALSE])), collapse = " "),
                       ": ", paste(res[bad], collapse = "; "))
    res
  }
  jobs <- function(fit, rung, rep)
    expand.grid(fit = fit, rung = rung, rep = rep, stringsAsFactors = FALSE)
  collect <- function(rows, field) do.call(rbind, unname(lapply(rows, "[[", field)))
  diagnostics <- stage(jobs(names(fits), c("A", "B"), seq_len(8L)))
  comparison <- mr_exp_assess_interval(collect(diagnostics, "intervals"), requested_interval)
  selected <- setNames(comparison$decisions$reporting_rung, comparison$decisions$fit)
  extra <- names(selected)[selected == "C"]
  if (length(extra)) diagnostics <- c(diagnostics, stage(jobs(extra, "C", seq_len(8L))))
  report_jobs <- data.frame(fit = names(selected), rung = unname(selected), rep = 9L)
  final <- setNames(stage(report_jobs), names(selected))
  chains <- collect(diagnostics, "intervals")
  assessment <- mr_exp_assess_interval(chains, requested_interval, collect(final, "intervals"))
  for (fit in names(final))
    final[[fit]]$intervals <- assessment$final_intervals[assessment$final_intervals$fit == fit, , drop = FALSE]
  # Existing callers use 'precision' as the one-sided lower summary.
  precision <- if (requested_interval == "lower")
    assessment$endpoint_precision[setdiff(names(assessment$endpoint_precision), c("requested_interval", "endpoint"))]
  else mr_exp_precision_summary(chains)
  c(list(original_fits = fits, provenance = provenance, streams = streams,
         ladder = ladder, selected = selected, chains = chains, precision = precision,
         precision_endpoint = "lower_95", parents = collect(c(diagnostics, final), "parents"),
         final = final), assessment)
}

# Single-analysis entry point. A writable checkpoint directory allows resume.
mr_exp_application_precision <- function(fit, checkpoint_dir, workers = 1L,
                                         master_seed = 20261204L, stream_group = 1L,
                                         requested_interval = "lower") {
  # The earlier two-fit drivers used learner names for the same on-disk slots.
  # A fresh public study retains the established single-fit layout.
  learner <- if (inherits(fit, "forestsearch")) fit$subgroup_method else fit$analysis$subgroup_method
  if (!is.character(checkpoint_dir) || length(checkpoint_dir) != 1L ||
      is.na(checkpoint_dir) || !nzchar(checkpoint_dir) ||
      (file.exists(checkpoint_dir) && !dir.exists(checkpoint_dir)))
    stop("checkpoint_dir must name a directory.", call. = FALSE)
  children <- list.dirs(checkpoint_dir, full.names = FALSE, recursive = FALSE)
  if (length(intersect(c("A", "B", "C"), children)) ||
      length(list.files(checkpoint_dir, pattern = "^[0-9]{2}-[a-f0-9]+\\.rds$")))
    stop("Supply the checkpoint root above the learner and rung directories.", call. = FALSE)
  legacy <- intersect(c("DINA", "GRF"), children)
  id <- "analysis"
  if (length(legacy)) {
    id <- toupper(learner)
    if (length(id) != 1L || !id %in% legacy || dir.exists(file.path(checkpoint_dir, "analysis")))
      stop("Ambiguous or incompatible checkpoint layout. Use the original study root or an empty directory.",
           call. = FALSE)
  }
  result <- mr_exp_precision_study(setNames(list(fit), id), setNames(stream_group, id),
                                   workers, checkpoint_dir, master_seed, requested_interval)
  structure(c(list(original_fit = fit, provenance = result$provenance[[1L]], streams = result$streams[[1L]],
         configurations = result$ladder[result$ladder$rung %in% result$chains$rung, ],
         diagnostic_intervals = result$chains, parent_counts = result$parents,
         precision = result$precision, precision_endpoint = result$precision_endpoint,
         reporting_rung = unname(result$selected[[1L]]), final_analysis = result$final[[1L]]$analysis),
    result[c("requested_interval", "endpoints", "endpoint_precision", "interval_assessment",
             "decisions", "final_intervals", "assessment_source_sha256")]), class = "mr_exp_precision")
}
