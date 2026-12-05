# Application-only adapter for the captured native Section 9B Cox maxeffCons
# call. Source from the forestsearch checkout with the accepted installation
# on .libPaths(). Reading the historical DINA/GRF files needs no adapter.
forest_mr_directory <- dirname(normalizePath(sys.frame(1L)$ofile, mustWork = TRUE))

forest_mr_scan <- local({
  scope <- new.env(parent = baseenv())
  function() {
    if (!exists("forest_winners", scope, inherits = FALSE)) {
      root <- normalizePath(file.path(forest_mr_directory, "../../../.."))
      cache <- file.path(root, "dev/scratch/gbsg_forest_v02/rcpp")
      dir.create(cache, recursive = TRUE, showWarnings = FALSE)
      Rcpp::sourceCpp(file.path(forest_mr_directory, "forest_winners.cpp"),
                      env = scope, cacheDir = cache, showOutput = FALSE)
    }
    scope$forest_winners
  }
})

forest_mr_floors <- function(clinical, admission, digits) {
  stopifnot(length(admission$effect_floor) == 1L,
            length(admission$consistency$c_cons) == 1L,
            length(admission$consistency$p_star) == 1L, length(digits) == 1L)
  effective <- getFromNamespace(".fs_pcons_eff", "forestsearch")(admission$consistency$p_star, digits)
  pmax(admission$effect_floor, admission$consistency$c_cons +
         stats::qnorm((1 + effective) / 2) * clinical$se_sub)
}

forest_mr_selector <- function(clinical, admission, digits) {
  floor <- forest_mr_floors(clinical, admission, digits)
  scan <- forest_mr_scan()
  function(beta) scan(beta, floor)
}

forest_mr_prepare <- function(capture) {
  fit <- capture$analysis
  x <- capture$native_mr_inputs
  if (!length(x$selected_members))
    stop("The native forest analysis selected no subgroup; no selected-target MR calibration.")
  cfg <- fit$args_call_all
  mr <- fit$mr_inference
  stopifnot(identical(cfg$subgroup_method, "consistency"),
            identical(cfg$sg_focus, "maxeffCons"),
            identical(x$spec$outcome_type, "survival"), identical(x$spec$effect_measure, "HR"),
            identical(x$multiplier, "gaussian"), identical(x$reselection, "maxeff"),
            identical(mr$ij_residual, "two_term"), identical(mr$ci_method, "ij"),
            identical(x$admission, fit$admission), isTRUE(x$include_complement),
            identical(cfg$consistency_method, "resample"),
            identical(x$sel, mr$selected_index))
  a <- x$asm
  m <- x$candidates[a$keep]
  n <- nrow(x$df)
  g <- length(m)
  ids <- as.character(x$df$id)
  stopifnot(identical(names(m), a$names), identical(dim(a$B), c(n, g)),
            all(is.finite(a$B)), all(is.finite(a$beta_hat)),
            all(is.finite(a$sigma_D) & a$sigma_D > 0),
            setequal(x$selected_members, m[[x$sel]]),
            identical(as.character(cfg$df.analysis[[cfg$id.name]]), ids), !anyDuplicated(ids))
  comp <- lapply(m, function(s) setdiff(seq_len(n), s))
  # Reuse every complement the original MR actually fitted, including its
  # failed fits. Complete the remaining columns with its own native assembler.
  bc <- x$Bc
  bh <- x$bh_c
  sd <- x$sdv_c
  stopifnot(identical(dim(bc), c(n, g)), length(bh) == g, length(sd) == g)
  rest <- setdiff(seq_len(g), x$winset)
  if (length(rest)) {
    added <- getFromNamespace(".fs_mr_assemble", "forestsearch")(x$df, comp[rest], x$spec)
    j <- rest[added$keep]
    bc[, j] <- added$B
    bh[j] <- added$beta_hat
    sd[j] <- added$sigma_D
  }
  unavailable <- !is.finite(bh) | !is.finite(sd) | colSums(!is.finite(bc)) > 0L
  bc[, unavailable] <- NA_real_
  bh[unavailable] <- sd[unavailable] <- NA_real_
  psi <- cbind(a$B, bc)
  dimnames(psi) <- list(ids, c(a$names, paste0(a$names, "^c")))
  clinical <- list(candidates = m, complement_members = comp, labels = a$names,
                   sizes = a$sizes, beta_sub = a$beta_hat, beta_comp = bh,
                   se_sub = a$sigma_D, se_comp = sd, log_scale = a$log_scale,
                   Psi = psi, subject_id = ids)
  stopifnot(identical(as.numeric(x$t_g), forest_mr_floors(clinical, x$admission, x$digits)))
  select <- forest_mr_selector(clinical, x$admission, x$digits)
  if (!identical(select(matrix(a$beta_hat, ncol = 1L)), x$sel))
    stop("The zero-perturbation native MR winner differs from the observed forest identity.")
  context <- list(df = x$df, candidates = x$candidates, selected_members = x$selected_members,
                  spec = x$spec, admission = x$admission, digits = x$digits,
                  effect_neighborhood = cfg$effect_neighborhood, mr_inference_args = cfg$mr_inference_args)
  engine <- environment(forestsearch::mr_exp_forestsearch_ci)
  members <- list(selected = m[[x$sel]], complement = comp[[x$sel]])
  native <- engine$mr_exp_native_intervals(fit, x$spec, members, native_reason = NULL)
  row_id <- rownames(x$df)
  comp_keys <- vapply(comp, function(member) paste(row_id[member], collapse = ","), "")
  structure(list(original_fit = fit, clinical = clinical, context = context,
                 assembled = a, members = members, subject_id = ids,
                 complement_keys = comp_keys, ordinary = native[native$method == "Naive unadjusted", ],
                 input_sha256 = capture$fingerprints), class = "gbsg_forest_fixed")
}

forest_mr_chain <- function(fixed, observed, star, inner, keep_winners = FALSE, streams = NULL) {
  stopifnot(inherits(fixed, "gbsg_forest_fixed"))
  ns <- asNamespace("forestsearch")
  engine <- environment(forestsearch::mr_exp_forestsearch_ci)
  ns$.fs_preserve_rng()
  x <- fixed$context
  ids <- fixed$subject_id
  banks <- list(observed, star, inner)
  for (i in seq_along(banks)) {
    engine$mr_exp_mr_calibration_validate_bank(banks[[i]], c("observed","outer","inner")[i],
                                                length(ids), c(2L,20L,2L)[i])
    if (!is.null(rownames(banks[[i]])) && !identical(rownames(banks[[i]]), ids))
      stop("Bank row names differ from the frozen native subject order.")
  }
  # Run the installed forest MR function directly as in forestsearch Section
  # 9B. Only its two clinical lookups and its Gaussian input bank are supplied.
  scope <- new.env(parent = ns)
  native_mr <- ns$fs_mr_inference
  environment(native_mr) <- scope
  scope$.fs_mr_assemble <- function(df, candidates, spec) {
    stopifnot(identical(candidates, x$candidates), identical(spec, x$spec))
    fixed$assembled
  }
  cf <- fixed$clinical
  scope$.fs_mr_pieces <- function(df_sub, spec) {
    stopifnot(identical(spec, x$spec))
    j <- match(paste(rownames(df_sub), collapse = ","), fixed$complement_keys)
    if (is.na(j)) stop("Unknown native complement rows.")
    if (!is.finite(cf$beta_comp[j])) return(NULL)
    m <- cf$complement_members[[j]]
    list(beta_hat = cf$beta_comp[j], sigma_D = cf$se_comp[j],
         dfbeta = cf$Psi[m, length(cf$labels) + j], log_scale = cf$log_scale)
  }
  scope$.fs_mr_multipliers <- function(n, draws, type) {
    stopifnot(identical(type, "gaussian"), n == nrow(observed), draws == ncol(observed))
    observed
  }
  opts <- x$mr_inference_args
  opts$draws <- ncol(observed)
  old <- fixed$original_fit$mr_inference
  mr <- do.call(native_mr, c(x[c("df", "candidates", "selected_members", "spec", "admission",
                                  "effect_neighborhood")],
                             list(reselection = old$settings$reselection,
                                  selection_rule = old$settings$selection_rule,
                                  pconsistency.digits = x$digits), opts))
  stopifnot(identical(mr$selected_index, old$selected_index),
            identical(mr$selected_label, old$selected_label))
  # Both levels of the installed calibration kernel see the forest-specific
  # admission and ranking map. Its numerator, roots, IJ and guards stay native.
  replay <- engine$mr_exp_native_calibration
  bindings <- new.env(parent = engine)
  bindings$mr_exp_native_learner_selector <- function(fit, admission, settings, neighborhood) {
    stopifnot(identical(settings$reselection, "maxeff"))
    forest_mr_selector(fit, admission, x$digits)
  }
  environment(replay) <- bindings
  cal <- do.call(replay, c(x[c("df", "candidates", "selected_members", "spec", "admission",
                              "effect_neighborhood", "mr_inference_args")],
                           list(mr = mr, observed_bank = observed, star = star, inner = inner,
                                strict_bank = TRUE, keep_winners = keep_winners, subject_id = ids,
                                clinical_fit = cf)))
  if (is.null(cal$states))
    stop("Forest chain failed its observed replay prerequisite: ",
         paste(unique(stats::na.omit(cal$intervals$reason)), collapse = " "))
  cal$conditioning <- "Native forest Section 9B MR family with per-draw effect and consistency admission."
  cal$bank_sizes <- c(observed = ncol(observed), outer = ncol(star), inner = ncol(inner))
  fit <- fixed$original_fit
  fit$mr_inference <- mr
  fit$mr_harm_confirmed <- isTRUE(mr$harm_flag)
  fit$args_call_all$mr_inference_args <- opts
  fit$mr_precision_explicit_bank <- TRUE
  native <- engine$mr_exp_native_intervals(fit, x$spec, fixed$members, native_reason = NULL,
                                          fixed_ordinary = fixed$ordinary)
  list(analysis = fit, members = fixed$members, subject_id = ids,
       intervals = engine$combine_intervals(native, cal$intervals), native_mr_added = FALSE,
       native_mr_refreshed = TRUE, native_mr_reason = NULL, calibration = cal,
       conditioning = cal$conditioning)
}

forest_mr_precision <- function(fixed, checkpoint_dir, workers = 1L, master_seed,
                                stream_group, requested_interval = "two-sided") {
  stopifnot(inherits(fixed, "gbsg_forest_fixed"), identical(requested_interval, "two-sided"))
  code <- file.path(find.package("forestsearch"), "R", "forestsearch.rdb")
  if (!identical(digest::digest(file = code, algo = "sha256"), fixed$input_sha256$package_code))
    stop("The installed numerical package differs from the native forest capture.")
  # Give the installed public workflow this fixed analysis and explicit chain.
  # Scoping is local to this invocation; the installed namespace stays intact.
  ns <- asNamespace("forestsearch")
  scope <- new.env(parent = ns)
  local_function <- function(f) { environment(f) <- scope; f }
  run <- local_function(forestsearch::mr_exp_application_precision)
  scope$mr_exp_precision_study <- local_function(ns$mr_exp_precision_study)
  scope$mr_exp_precision_compute <- local_function(ns$mr_exp_precision_compute)
  scope$mr_exp_precision_prepare <- function(saved) {
    stopifnot(identical(saved, fixed$original_fit))
    fixed
  }
  scope$mr_exp_precision_chain <- forest_mr_chain
  scope$mr_exp_precision_provenance <- function(f) {
    p <- ns$mr_exp_precision_provenance(f)
    files <- file.path(forest_mr_directory, c("forest_replay.R", "forest_winners.cpp"))
    p$forest_adapter_sha256 <- stats::setNames(vapply(files, digest::digest, "",
                                    algo = "sha256", file = TRUE), basename(files))
    p$native_input_sha256 <- f$input_sha256
    p
  }
  forest_mr_scan()  # load once in the parent before the eight streams fork
  run(fixed$original_fit, checkpoint_dir, workers, master_seed, stream_group, requested_interval)
}
