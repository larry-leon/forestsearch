# Compatibility entry. Source the same package implementation into the caller's
# environment so existing experimental tests can still supply their own fixtures.
source("development_experimental/mr_exp_application_chain.R", local = TRUE)
sys.source("R/mr_exp_engine_resources.R", envir = environment())
mr_exp_resource_dir <- local({
  path <- normalizePath("inst/mr-exp", mustWork = TRUE)
  function() path
})
sys.source("R/mr_exp_application_precision.R", envir = environment())
