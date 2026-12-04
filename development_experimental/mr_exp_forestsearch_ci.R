# Compatibility entry for analyses run from the source checkout.
mr_exp_forestsearch_ci <- local({
  mr_exp_resource_dir <- function() "inst/mr-exp"
  sys.source("R/mr_exp_forestsearch_ci.R", envir = environment())
  mr_exp_forestsearch_ci
})
