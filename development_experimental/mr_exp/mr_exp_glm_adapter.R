# Experimental adapter contract only; no fit or influence computation occurs.

mr_exp_glm_adapter <- function(data, candidates, outcome, treatment,
                               estimand, subject_id, family, link,
                               effect_measure, fit_args = list()) {
  stop("Architecture scaffold only; implementation is not authorized.", call. = FALSE)
}
