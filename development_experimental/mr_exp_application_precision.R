# Opt-in numerical repeatability study for one saved DINA/GRF analysis.
# Source from the forestsearch root after pkgload::load_all(".").
source("development_experimental/mr_exp_application_chain.R", local = TRUE)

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
  paths <- c("R/fs_mr_inference.R", "R/fs_mr_inference_methods.R", "R/fs_mr_field_uniform.R", "development_experimental/mr_exp_application_chain.R",
             "development_experimental/mr_exp_application_precision.R",
             "development_experimental/mr_exp_forestsearch_ci.R",
             file.path("development_experimental/mr_exp", paste0(c(
               "mr_exp_mr_calibration", "mr_exp_blocked_calibration",
               "mr_exp_forest_identifier", "mr_exp_native_reference",
               "mr_exp_native_calibration"), ".R")))
  options <- fixed$original_fit$args_call_all
  hash <- function(x) digest::digest(x, algo = "sha256", serializeVersion = 2L)
  list(clinical_sha256 = hash(fixed$clinical), subject_sha256 = hash(fixed$subject_id),
       analysis_sha256 = hash(list(options, fixed$original_fit$grp.consistency$out_sg$candidates,
                                  fixed$context, fixed$original_fit$mr_inference$settings)),
       source_sha256 = setNames(vapply(paths, function(path)
           digest::digest(file = path, algo = "sha256"), ""), paths),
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
    stopifnot(identical(as.integer(g$rep), seq_len(8L)))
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
                                   master_seed = 20261204L) {
  stopifnot(is.list(fits), length(fits) > 0L, !is.null(names(fits)), !anyDuplicated(names(fits)),
            all(grepl("^[A-Za-z0-9_-]+$", names(fits))),
            length(workers) == 1L, is.finite(workers), workers >= 1L,
            workers == as.integer(workers), !anyDuplicated(stream_groups),
            identical(names(fits), names(stream_groups)))
  ladder <- mr_exp_precision_ladder()
  fixed <- lapply(fits, mr_exp_precision_prepare)
  provenance <- lapply(fixed, mr_exp_precision_provenance)
  streams <- lapply(stream_groups, function(group) mr_exp_precision_streams(master_seed, group))

  run_chain <- function(fit, rung, rep) {
    sizes <- ladder[match(rung, ladder$rung), , drop = FALSE]
    seed <- streams[[fit]][[rep]]
    signature <- list(provenance = provenance[[fit]], sizes = sizes, streams = seed, rep = rep)
    key <- digest::digest(signature, algo = "sha256", serializeVersion = 2L)
    path <- file.path(checkpoint_dir, fit, rung, sprintf("%02d-%s.rds", rep, key))
    if (file.exists(path)) {
      saved <- readRDS(path)
      if (!identical(saved$key, key)) stop("Inconsistent checkpoint ", path)
      return(saved)
    }
    start <- proc.time()[["elapsed"]]
    banks <- mr_exp_precision_banks(fixed[[fit]]$subject_id, sizes, seed)
    result <- do.call(mr_exp_precision_chain, c(list(fixed = fixed[[fit]], streams = seed), banks))
    # The selector can be reconstructed from the retained native fit and controls.
    result$calibration$selector <- NULL
    result$calibration$bank_streams <- seed
    result$calibration$bank_origins <- c(observed = "stream start", outer = "first substream",
                                         inner = "second substream, shared between parents")
    intervals <- mr_exp_precision_records(result, fixed[[fit]], sizes)
    meta <- data.frame(fit, rung, rep, elapsed = proc.time()[["elapsed"]] - start)
    decorate <- function(rows) {
      if (is.null(rows) || !nrow(rows)) return(NULL)
      cbind(meta[rep.int(1L, nrow(rows)), , drop = FALSE], rows, row.names = NULL)
    }
    saved <- list(key = key, intervals = decorate(intervals),
                  parents = decorate(result$calibration$parent_counts))
    if (rep == 9L) saved$analysis <- result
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
  comparison <- mr_exp_precision_summary(collect(diagnostics, "intervals"))
  selected <- setNames(rep("B", length(fits)), names(fits))
  for (fit in names(fits)) {
    assess <- comparison[comparison$fit == fit & comparison$rung == "B" &
                           comparison$method == "calibrated_ordinary", , drop = FALSE]
    if (nrow(assess) != 2L || any(assess$status != "met")) selected[fit] <- "C"
  }
  extra <- names(selected)[selected == "C"]
  if (length(extra)) diagnostics <- c(diagnostics, stage(jobs(extra, "C", seq_len(8L))))
  report_jobs <- data.frame(fit = names(selected), rung = unname(selected), rep = 9L)
  final <- setNames(stage(report_jobs), names(selected))
  chains <- collect(diagnostics, "intervals")
  precision <- mr_exp_precision_summary(chains)
  for (fit in names(final)) {
    r <- final[[fit]]$intervals
    p <- precision[precision$fit == fit & precision$rung == selected[[fit]], ]
    r$precision_status <- p$status[match(paste(r$target, r$method), paste(p$target, p$method))]
    r$precision_status[!r$lower_available] <- "final lower bound unavailable"
    final[[fit]]$intervals <- r
  }
  list(original_fits = fits, provenance = provenance, streams = streams,
       ladder = ladder, selected = selected, chains = chains, precision = precision,
       parents = collect(c(diagnostics, final), "parents"), final = final)
}

# Single-analysis entry point. A writable checkpoint directory allows resume.
mr_exp_application_precision <- function(fit, checkpoint_dir, workers = 1L,
                                         master_seed = 20261204L, stream_group = 1L) {
  result <- mr_exp_precision_study(list(analysis = fit), c(analysis = stream_group),
                                   workers, checkpoint_dir, master_seed)
  list(original_fit = fit, provenance = result$provenance[[1L]], streams = result$streams[[1L]],
       configurations = result$ladder[result$ladder$rung %in% result$chains$rung, ],
       diagnostic_intervals = result$chains, parent_counts = result$parents,
       precision = result$precision, reporting_rung = unname(result$selected[[1L]]),
       final_intervals = result$final[[1L]]$intervals, final_analysis = result$final[[1L]]$analysis)
}
