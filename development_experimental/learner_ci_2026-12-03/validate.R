# Focused checks on fitted observed data, run from the forestsearch checkout.
Sys.setenv("_R_CHECK_LIMIT_CORES_" = "TRUE", OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
pkgload::load_all(".", quiet = TRUE)
source("development_experimental/mr_exp_forestsearch_ci.R")
study <- "development_experimental/learner_ci_2026-12-03"
source(file.path(study, "examples.R"))
examples <- learner_ci_examples()
new_methods <- c("calibrated_ij", "calibrated_ordinary")
endpoints <- c("lower_95", "upper_95", "lower_95_two_sided", "upper_95_two_sided")
draws <- function(n, b) matrix(rnorm(n * b), nrow = n)
n <- nrow(examples$dina$df.analysis)
set.seed(144L)  # The same Gaussian observed bank used by the direct native reference.
observed <- draws(n, 128L)
# Independently regenerate the documented separate random-number substreams.
paired_banks <- function(n) {
  getFromNamespace(".fs_preserve_rng", "forestsearch")()
  RNGkind("L'Ecuyer-CMRG")
  set.seed(711L)
  outer <- parallel::nextRNGSubStream(.Random.seed)
  inner <- parallel::nextRNGSubStream(outer)
  assign(".Random.seed", outer, envir = .GlobalEnv)
  star <- draws(n, 96L)
  assign(".Random.seed", inner, envir = .GlobalEnv)
  list(observed_bank = observed, star = star, inner = draws(n, 80L), keep_winners = TRUE)
}
settings <- paired_banks(n)
automatic <- list(outer_draws = 96L, inner_draws = 80L, seed = 711L)
compare <- function(x, y, label) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  if (length(x) != length(y) || !identical(is.na(x), is.na(y)))
    stop("Availability mismatch in ", label)
  err <- max(c(0, abs(x - y)), na.rm = TRUE)
  if (!is.finite(err) || err > 1e-9) stop(label, " differs by ", err)
  err
}

# Independent scalar specification for the two primary examples: their native
# MR ranks the maximum clinical effect among eligible candidates on each draw.
# Read the fitted influence columns supplied to the engine, then do the
# selection, centering, finite-bank correction and quantile inversion here.
scalar_check <- function(result, native, banks) {
  cal <- result$calibration
  fit <- cal$fit
  g <- seq_along(fit$beta_sub)
  block <- length(g)
  base <- c(fit$beta_sub, fit$beta_comp)
  ordinary <- sqrt(colSums(fit$Psi^2))
  floor <- native$admission$effect_floor
  pick <- function(beta) {
    pass <- which(beta[g] >= floor)
    if (!length(pass)) return(NA_integer_)
    pass[which.max(beta[pass])]
  }
  project <- function(bank) crossprod(fit$Psi, bank)
  summarize_target <- function(state, inc, bank, win, h, offset) {
    id <- h + offset
    s <- inc[cbind(win + offset, seq_along(win))]
    fixed <- inc[id, ]
    ok <- which(is.finite(s) & is.finite(fixed))
    if (length(ok) < 2L) return(c(mr = NA, ij = NA, ord = NA, count = length(ok)))
    bias <- mean(s[ok]) + mean(fixed[ok])
    mr <- state[id] - bias
    residual <- bias - s[ok] - fixed[ok]
    weights <- bank[, ok, drop = FALSE]
    cov <- drop(sweep(weights, 1L, rowMeans(weights)) %*% residual) / length(ok)
    raw <- sum(cov^2)
    corrected <- raw - nrow(bank) * mean(residual^2) / length(ok)
    se <- if (corrected > 0) sqrt(corrected) else if (raw > 0) sqrt(raw) else ordinary[id]
    c(mr = unname(mr), ij = unname((mr - base[id]) / se),
      ord = unname((mr - base[id]) / ordinary[id]), count = length(ok))
  }
  h0 <- pick(base)
  observed_winners <- apply(base + project(banks$observed_bank), 2L, pick)
  stopifnot(identical(as.integer(observed_winners), as.integer(native$mr_inference$reselection$winner)))
  parents <- base + project(banks$star)
  inc <- project(banks$inner)
  parent_h <- apply(parents, 2L, pick)
  stopifnot(identical(as.integer(parent_h), as.integer(cal$states$selected_index)))
  children <- vapply(seq_along(parent_h), function(j) apply(parents[, j] + inc, 2L, pick),
                     integer(ncol(banks$inner)))
  stopifnot(identical(unname(children), unname(attr(cal$states, "inner_winners"))))
  metrics <- list()
  for (target in c("selected", "complement")) {
    sub <- target == "selected"
    offset <- if (sub) 0L else block
    ref <- if (sub) native$mr_inference else native$mr_inference$complement
    center <- if (native$mr_inference$log_scale) log(ref$debiased$est) else ref$debiased$est
    rows <- result$intervals[result$intervals$target == target, ]
    r <- rows[rows$method == "Original normal MR-IJ", ]
    if (!nrow(r)) stop("Native original-IJ rows are missing")
    err_mr <- compare(r$estimate, center, "native MR")
    expected <- center + ref$debiased$se_ij_two_term * qnorm(c(.05, .95, .025, .975))
    err_ij <- compare(unlist(r[endpoints]), expected, "native original-IJ intervals")
    suffix <- if (sub) "sub" else "comp"
    original <- cal$observed
    err_ref <- compare(c(original[[paste0("mr_", suffix)]],
                         original[[paste0("bias_", suffix, "_selection")]],
                         original[[paste0("bias_", suffix, "_fixed")]],
                         original[[paste0("ij_", suffix, "_se")]]),
                       c(center, ref$selection_bias, ref$fixed_bias, ref$debiased$se_ij_two_term),
                       "reconstructed MR, both corrections and IJ SE")
    scalar <- vapply(seq_along(parent_h), function(j) {
      if (is.na(parent_h[j])) return(c(mr = NA_real_, ij = NA_real_, ord = NA_real_, count = NA_real_))
      summarize_target(parents[, j], inc, banks$inner, children[, j], parent_h[j], offset)
    }, numeric(4))
    compare(scalar["count", ], cal$states[[paste0("n_inner_", suffix)]], "target-specific usable inner sets")
    err_root <- compare(scalar["ij", ], cal$states[[paste0("T_", suffix)]], "scalar IJ roots")
    errors <- counts <- numeric(2)
    for (k in seq_along(new_methods)) {
      r <- rows[rows$method == new_methods[k], ]
      roots <- scalar[if (k == 1L) "ij" else "ord", ]
      qr <- quantile(roots, c(.95, .05, .975, .025), type = 1L, names = FALSE, na.rm = TRUE)
      denom <- if (k == 1L) ref$debiased$se_ij_two_term else ordinary[h0 + offset]
      errors[k] <- compare(unlist(r[endpoints]), center - denom * qr, "calibrated endpoints")
      counts[k] <- sum(is.finite(roots))
      stopifnot(nrow(r) == 1L, r$available, counts[k] == r$usable_roots,
                r$outer_draws == ncol(banks$star))
    }
    metrics[[target]] <- data.frame(target, observed_draws = ncol(banks$observed_bank),
      native_observed_usable = ref$debiased$ij_draws, outer_draws = ncol(banks$star),
      inner_draws = ncol(banks$inner), ij_roots = counts[1], ordinary_roots = counts[2],
      matched_parent_identities = length(parent_h), matched_child_identities = length(children),
      native_mr_error = err_mr, native_IJ_endpoint_error = err_ij,
      observed_reconstruction_error = err_ref, scalar_IJ_root_error = err_root,
      scalar_IJ_endpoint_error = errors[1], scalar_ordinary_endpoint_error = errors[2])
  }
  do.call(rbind, metrics)
}

records <- estimates <- parity <- list()
record <- function(name, result) {
  native <- result$analysis
  members <- result$members
  if (length(native$sg.harm)) {
    ix <- which(native$grp.consistency$sg.harm.id == 1L)
    stopifnot(identical(as.integer(members$selected), ix),
              identical(as.integer(members$complement), setdiff(seq_len(nrow(native$df.est)), ix)))
  }
  tab <- result$intervals
  cal <- tab[tab$method %in% new_methods, ]
  stopifnot(nrow(cal) == 4L, all(nzchar(cal$reason[!cal$available])),
            all(cal$available == apply(is.finite(as.matrix(cal[endpoints])), 1L, all)))
  records[[name]] <<- data.frame(example = name,
    rule = if (length(native$sg.harm)) paste(native$sg.harm, collapse = " & ") else NA_character_,
    n_selected = length(members$selected), n_complement = length(members$complement),
    n_native_mr_candidates = if (length(native$mr_inference$n_family)) native$mr_inference$n_family else NA_integer_,
    calibrated_rows_available = sum(cal$available))
  estimates[[name]] <<- data.frame(example = name, tab, row.names = NULL)
  invisible(cal)
}

fitted <- list()
for (name in names(examples)) {
  args <- examples[[name]]
  rng <- .Random.seed
  result <- do.call(mr_exp_forestsearch_ci, c(args, list(calibration = settings)))
  stopifnot(identical(rng, .Random.seed))
  native <- do.call(forestsearch::forestsearch, c(args, list(mr_inference = TRUE)))
  stopifnot(identical(result$analysis$sg.harm, native$sg.harm))
  record(name, result)
  parity[[name]] <- data.frame(example = name, scalar_check(result, native, settings))
  fitted[[name]] <- result
}

# Reuse just the paired native/scalar checks without rewriting the saved study.
arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) == 2L && identical(arguments[1L], "--parity-only")) {
  write.csv(do.call(rbind, parity), arguments[2L], row.names = FALSE)
  quit(status = 0L)
}

# Cached learner input uses the existing API. The standalone fitted-object
# path also reuses an existing MR result, including its specific multiplier law.
cached <- examples$dina
cached$dina_res <- fitted$dina$analysis$dina_res
again <- do.call(mr_exp_forestsearch_ci, c(cached, list(calibration = automatic)))
compare(unlist(again$intervals[endpoints]), unlist(fitted$dina$intervals[endpoints]),
        "cached DINA fit and automatic Gaussian banks")
record("dina_cached", again)

# Other native options. Check all three discovery-based identifiers with the
# native run that is permitted for them (selection and its unadjusted effects).
for (name in c("dina_statistic", "grf_dr", "grf_tree")) {
  args <- if (name == "dina_statistic") examples$dina else examples$grf
  if (name == "dina_statistic") args$dina_select_statistic <- "dina"
  if (name == "grf_dr") args$grf_select_statistic <- "dr"
  if (name == "grf_tree") args$grf_selection <- "tree"
  ref <- do.call(forestsearch::forestsearch, c(args, list(mr_inference = FALSE)))
  res <- do.call(mr_exp_forestsearch_ci, c(args, list(calibration = automatic)))
  cal <- record(name, res)
  stopifnot(identical(ref$sg.harm, res$analysis$sg.harm), length(ref$sg.harm) > 0L,
            !any(cal$available), is.null(res$analysis$mr_inference),
            all(res$intervals$available[res$intervals$method == "Naive unadjusted"]))
}

# The native complement here has zero subjects; selected-subgroup inference
# remains usable and so do its calibrated intervals.
whole <- examples$dina
whole$sg_focus <- "maxSG"
whole$hr.threshold <- .5
whole_result <- do.call(mr_exp_forestsearch_ci, c(whole, list(calibration = automatic)))
av <- record("dina_whole_sample", whole_result)
stopifnot(length(whole_result$members$selected) == n, length(whole_result$members$complement) == 0L,
          all(av$available[av$target == "selected"]), !any(av$available[av$target == "complement"]))

# Three native configurations with their requested alternatives preserved.
binary <- examples$dina
binary$outcome_type <- "binary"
binary$outcome.name <- "event_sim"
binary$event.name <- NULL
binary$effect_measure <- "OR"
binary$adverse_outcome <- TRUE
binary$hr.threshold <- .5
binary$dina_args$cens_type <- NULL
binary$mr_inference_args$ci_method <- "wald"
rbin <- do.call(mr_exp_forestsearch_ci, c(binary, list(calibration = automatic)))
av <- record("dina_binary_wald", rbin)
stopifnot(all(av$available), all(c("Native MR Wald", "Original normal MR-IJ") %in% rbin$intervals$method))

pareto <- examples$grf
pareto$sg_focus <- "effMaxSG"
pareto$selection_rule <- "pareto"
rpar <- do.call(mr_exp_forestsearch_ci, c(pareto, list(calibration = automatic)))
av <- record("grf_pareto", rpar)
stopifnot(all(av$available), rpar$analysis$mr_inference$settings$selection_rule == "pareto")

poisson <- examples$grf
poisson$mr_inference_args$multiplier <- "poisson"
poisson$mr_inference_args$ci_method <- "field"
poisson$mr_inference_args$field_R_out <- 40L
poisson$mr_inference_args$field_R_in <- 25L
rp <- do.call(mr_exp_forestsearch_ci, c(poisson, list(calibration = automatic)))
av <- record("grf_poisson_field", rp)
stopifnot(!any(av$available), all(grepl("gaussian", av$reason, ignore.case = TRUE)),
          !is.null(rp$analysis$mr_inference$field),
          all(rp$intervals$available[rp$intervals$method == "Original normal MR-IJ"]))

none <- examples$dina
none$hr.threshold <- 1e6
rn <- do.call(mr_exp_forestsearch_ci, c(none, list(calibration = automatic)))
av <- record("dina_no_selection", rn)
stopifnot(is.null(rn$analysis$sg.harm), !any(av$available))

# Use the completed DINA fit (including its native MR) with no re-identification.
for (name in c("dina", "grf")) {
  prior <- fitted[[name]]
  rng <- .Random.seed
  saved <- mr_exp_forestsearch_ci(prior$analysis, calibration = automatic)
  av <- record(paste0(name, "_saved_fit"), saved)
  stopifnot(identical(saved$analysis, prior$analysis), all(av$available),
            identical(rng, .Random.seed))
  compare(unlist(saved$intervals[endpoints]), unlist(prior$intervals[endpoints]), "saved native fit")
}

# An existing fit may have no MR stage. Opting in must keep its observed
# learner and members and agree with running native MR during identification.
for (name in names(examples)) {
  args <- examples[[name]]
  opts <- args$mr_inference_args
  args$mr_inference_args <- NULL
  prior <- do.call(forestsearch::forestsearch, args)
  stopifnot(is.null(prior[["mr_inference"]]))
  rng <- .Random.seed
  added <- mr_exp_forestsearch_ci(prior, mr_inference_args = opts, calibration = automatic)
  av <- record(paste0(name, "_add_mr_to_saved_fit"), added)
  stopifnot(all(av$available), is.null(prior[["mr_inference"]]), identical(rng, .Random.seed),
            identical(prior$sg.harm, added$analysis$sg.harm),
            identical(prior$grp.consistency, added$analysis$grp.consistency))
  compare(unlist(added$intervals[endpoints]), unlist(fitted[[name]]$intervals[endpoints]),
          "adding MR to existing fit versus fresh analysis")
}

# Stored-Wald compatibility diagnostic: discard the selected target's recorded
# IJ scale and variance while retaining the observed model, bank and native
# means. Exact two-term reconstruction recovers the original calibrated limits.
partial <- rbin$analysis
partial$mr_inference$debiased[c("se_ij_two_term", "se_ij", "var_ij")] <- NULL
legacy <- mr_exp_forestsearch_ci(partial, calibration = automatic)
av <- record("dina_saved_recovered_IJ", legacy)
stopifnot(identical(legacy$analysis, partial), all(av$available),
          all(legacy$intervals$available[legacy$intervals$method == "Native MR Wald"]))
recover <- function(x) {
  rows <- x$intervals$method %in% c(new_methods, "Original normal MR-IJ")
  unlist(x$intervals[rows, endpoints], use.names = FALSE)
}
compare(recover(legacy), recover(rbin), "original IJ and calibrated limits recovered on the verified bank")
wrong <- settings
wrong$observed_bank <- -wrong$observed_bank
mismatch <- mr_exp_forestsearch_ci(fitted$dina$analysis, calibration = wrong)
av <- record("dina_saved_wrong_bank", mismatch)
stopifnot(identical(mismatch$analysis, fitted$dina$analysis), !any(av$available),
          all(mismatch$intervals$available[mismatch$intervals$method == "Original normal MR-IJ"]))

save_table <- function(x, name) {
  table <- do.call(rbind, x)
  rownames(table) <- NULL
  write.csv(table, file.path(study, "results", name), row.names = FALSE, na = "")
  table
}
print(save_table(records, "configurations.csv"), row.names = FALSE)
print(save_table(parity, "parity.csv"), row.names = FALSE)
invisible(save_table(estimates, "intervals.csv"))
