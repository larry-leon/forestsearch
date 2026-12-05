# Single fixed-draw Cox maxeffCons calibration for the prepared v02 forest
# analysis. Source this file from the checkout with the updated package loaded.
# The historical capture, original source and original result stay intact.
forest_mr_fixed_ci <- local({
  # The historical script locates itself from frame 1. Load its single pure
  # threshold definition without starting that script or relying on the
  # caller's stack depth. This also preserves its recorded source identity.
  sources <- Filter(function(x) is.character(x) && length(x) == 1L,
                    lapply(sys.frames(), function(frame) frame[["ofile"]]))
  if (!length(sources)) stop("Load forest_parallel.R with source().")
  adapter_dir <- dirname(normalizePath(sources[[length(sources)]], mustWork = TRUE))
  definitions <- parse(file.path(adapter_dir, "forest_replay.R"), keep.source = FALSE)
  floors <- Filter(function(expr) is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
                   identical(expr[[2L]], as.name("forest_mr_floors")), as.list(definitions))
  if (length(floors) != 1L) stop("Cannot locate the historical forest_mr_floors definition.")
  eval(floors[[1L]], envir = environment())
  rm(sources, definitions, floors)

  selector <- function(clinical, admission, digits) {
    cpp <- file.path(adapter_dir, "forest_winners.cpp")
    cache <- file.path(tempdir(), "forestsearch-fixed-selector")
    dir.create(cache, showWarnings = FALSE)
    # The historical scan is deterministic. Its default sourceCpp wrapper
    # initializes .Random.seed even without a draw. Disable only that generated
    # RNGScope, leaving every line of the actual scan intact.
    code <- readLines(cpp, warn = FALSE)
    export <- which(code == "// [[Rcpp::export]]")
    stopifnot(length(export) == 1L)
    code[export] <- "// [[Rcpp::export(rng = false)]]"
    build <- Rcpp::sourceCpp(code = paste(code, collapse = "\n"),
                             env = new.env(parent = baseenv()), cacheDir = cache)
    wrapper <- paste0(basename(build$cppSourcePath), ".R")
    loader <- normalizePath(file.path(build$buildDirectory, wrapper), mustWork = TRUE)
    bindings <- list2env(list(loader = loader, floors = forest_mr_floors(clinical, admission, digits)),
                         parent = baseenv())
    eval(quote(function(beta) {
      utils::getFromNamespace(".mr_exp_forest_worker_scan", "forestsearch")(loader, beta, floors)
    }), envir = bindings)
  }

  function(fixed, calibration = list(), parallel_args = NULL) {
    stopifnot(inherits(fixed, "gbsg_forest_fixed"))
    engine <- environment(forestsearch::mr_exp_forestsearch_ci)
    engine$check_names(calibration, "calibration")
    controls <- c("star", "inner", "outer_draws", "inner_draws", "seed", "keep_winners")
    unknown <- setdiff(names(calibration), controls)
    if (length(unknown)) stop("Unknown forest calibration control: ", paste(unknown, collapse = ", "))
    fit <- fixed$original_fit
    x <- fixed$context
    mr <- fit$mr_inference
    stopifnot(identical(fit$args_call_all$sg_focus, "maxeffCons"),
              identical(mr$settings$reselection, "maxeff"),
              identical(mr$settings$multiplier, "gaussian"), identical(mr$ij_residual, "two_term"))
    outer <- engine$bank_size(calibration$outer_draws, calibration$star, 1000L, 20L, "Outer")
    inner <- engine$bank_size(calibration$inner_draws, calibration[["inner"]], 500L, 2L, "Inner")
    seed <- calibration$seed
    if (is.null(seed)) seed <- x$mr_inference_args$seed
    stopifnot(is.numeric(seed), length(seed) == 1L, is.finite(seed),
              abs(seed) <= .Machine$integer.max, seed == floor(seed))
    keep <- calibration$keep_winners
    if (is.null(keep)) keep <- FALSE
    stopifnot(is.logical(keep), length(keep) == 1L, !is.na(keep))
    banks <- engine$make_banks(fixed$subject_id, calibration, outer, inner, seed)

    replay <- engine$mr_exp_native_calibration
    bindings <- new.env(parent = environment(replay))
    bindings$mr_exp_native_learner_selector <- function(fit, admission, settings, neighborhood) {
      stopifnot(identical(settings$reselection, "maxeff"))
      selector(fit, admission, x$digits)
    }
    environment(replay) <- bindings
    # PSOCK startup records this call on every node. Keep the fitted object,
    # selector binding and multiplier banks out of the recorded expression.
    cal <- replay(df = x$df, candidates = x$candidates, selected_members = x$selected_members,
                  spec = x$spec, admission = x$admission, effect_neighborhood = x$effect_neighborhood,
                  mr_inference_args = x$mr_inference_args, mr = mr, observed_bank = NULL,
                  star = banks$star, inner = banks$inner, clinical_fit = fixed$clinical,
                  subject_id = fixed$subject_id, include_complement = TRUE,
                  keep_winners = keep, parallel_args = parallel_args)
    cal$conditioning <- "Native forest Section 9B MR family with per-draw effect and consistency admission."
    cal$bank_sizes <- c(observed = mr$settings$draws, outer = outer, inner = inner)
    cal$seed <- seed
    native <- engine$mr_exp_native_intervals(fit, x$spec, fixed$members,
                                             native_reason = NULL, fixed_ordinary = fixed$ordinary)
    structure(list(analysis = fit, members = fixed$members, subject_id = fixed$subject_id,
                   intervals = engine$combine_intervals(native, cal$intervals),
                   native_mr_added = FALSE, calibration = cal, conditioning = cal$conditioning),
              class = "mr_exp_calibration")
  }
})
