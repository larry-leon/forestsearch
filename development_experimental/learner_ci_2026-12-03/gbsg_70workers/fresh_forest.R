# Use the installed forestsearch and its single-calibration engine. The local
# adapter directory contains the v02 clinical preparation and maxeffCons scan.
fresh_forest <- local({
  sources <- Filter(function(x) is.character(x) && length(x) == 1L,
                    lapply(sys.frames(), function(frame) frame[["ofile"]]))
  if (!length(sources)) stop("Load fresh_forest.R with source().")
  adapter <- file.path(dirname(normalizePath(tail(sources, 1L)[[1L]])), "adapter")
  source(file.path(adapter, "forest_replay.R"), local = TRUE)
  source(file.path(adapter, "forest_parallel.R"), local = TRUE)
  rm(sources, adapter)

  native_once <- function(opts) {
    # The native search discards its MR frame. The v02 exit observer retains
    # only the fitted coordinates and family used by this invocation.
    fields <- c("df", "candidates", "spec", "admission", "selected_members", "asm", "sel",
                "t_g", "reselection", "digits", "ij_residual", "multiplier",
                "include_complement", "winset", "Bc", "bh_c", "sdv_c")
    captured <- NULL
    observe <- function(frame) {
      if (!is.null(captured)) stop("Multiple forest MR calls in the application")
      retained <- intersect(fields, ls(frame, all.names = TRUE))
      captured <<- mget(retained, envir = frame, inherits = FALSE)
      invisible(NULL)
    }
    previous <- options(forestsearch.gbsg_fresh_observer = observe)
    on.exit(options(previous), add = TRUE)
    ns <- asNamespace("forestsearch")
    trace("fs_mr_inference", where = ns, print = FALSE,
          exit = quote(getOption("forestsearch.gbsg_fresh_observer")(environment())))
    on.exit(untrace("fs_mr_inference", where = ns), add = TRUE)
    fit <- do.call(forestsearch::forestsearch, opts)
    list(analysis = fit, native_mr_inputs = captured)
  }

  function(opts, calibration, parallel_args) {
    opts$parallel_args <- parallel_args
    stopifnot(identical(opts$subgroup_method, "consistency"),
              identical(opts$sg_focus, "maxeffCons"))
    captured <- native_once(opts)
    fit <- captured$analysis
    message("Forest native search and observed MR returned.")
    if (!length(fit$sg.harm) || is.null(fit$mr_inference$debiased)) {
      engine <- environment(forestsearch::mr_exp_forestsearch_ci)
      reason <- if (!length(fit$sg.harm)) "The native forest search selected no subgroup." else
        "The native forest search returned no two-term MR estimate for its selection."
      ref <- engine$mr_exp_native_record(fit, reason = reason)
      cal <- list(intervals = engine$mr_exp_native_calibration_rows(
        fit$mr_inference, reason, calibration$outer_draws))
      if (!length(ref$members$selected)) ref$members$complement <- seq_along(ref$subject_id)
      return(structure(list(analysis = fit, members = ref$members, subject_id = ref$subject_id,
                            intervals = engine$combine_intervals(ref$intervals, cal$intervals),
                            native_mr_reason = reason, calibration = cal), class = "mr_exp_calibration"))
    }
    stopifnot(identical(fit$mr_inference$selected_index, captured$native_mr_inputs$sel))
    fixed <- forest_mr_prepare(captured)
    message("Forest clinical inputs prepared. Starting fixed-bank calibration.")
    forest_mr_fixed_ci(fixed, calibration = calibration, parallel_args = parallel_args)
  }
})
