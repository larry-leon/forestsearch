# Experimental adapter contract only; no fit or influence computation occurs.

mr_exp_cox_adapter <- function(data, candidates, formula, treatment,
                               subject_id, ties = "efron", timefix = TRUE,
                               fit_args = list()) {
  stop("Architecture scaffold only; implementation is not authorized.", call. = FALSE)
}
