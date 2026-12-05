#' @useDynLib forestsearch, .registration = TRUE, .fixes = "C_"
NULL

# A sourceCpp function contains a native address that is valid only in the
# process that loaded its library. Keep these functions private to each R
# session. The experimental forest adapter sends only the generated loader's
# path and the vector of native admission floors to calibration workers.
.mr_exp_forest_worker_scan <- local({
  cache <- new.env(parent = emptyenv())
  function(loader, beta, floors) {
    scan <- cache[[loader]]
    if (is.null(scan)) {
      bindings <- new.env(parent = baseenv())
      sys.source(loader, envir = bindings)
      scan <- bindings$forest_winners
      if (!is.function(scan)) stop("The forest selector loader has no forest_winners function.")
      cache[[loader]] <- scan
    }
    scan(beta, floors)
  }
})
