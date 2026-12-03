# Experimental MR architecture contract only.
# These functions are deliberately unimplemented and are not package code.

mr_exp_prepare <- function(data, candidates, adapter, adapter_args = list(),
                           subject_id = NULL, selection_spec) {
  stop("Architecture scaffold only; implementation is not authorized.", call. = FALSE)
}

mr_exp_nested_studentize <- function(prepared, selection_spec, multiplier_streams,
                                     level = 0.95) {
  stop("Architecture scaffold only; implementation is not authorized.", call. = FALSE)
}

mr_exp_iterated_prepivot <- function(prepared, selection_spec, multiplier_streams,
                                     level = 0.95) {
  stop("Architecture scaffold only; implementation is not authorized.", call. = FALSE)
}
