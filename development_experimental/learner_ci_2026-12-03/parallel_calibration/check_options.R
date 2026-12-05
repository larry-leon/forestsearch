# Check public new-data option routing at the native-search boundary.
# The capture returns before a learner fit or a bank can be generated.
lib <- normalizePath(commandArgs(TRUE)[[1]])
.libPaths(c(lib, .libPaths()))
library(forestsearch)
stopifnot(dirname(find.package("forestsearch")) == lib)

ci <- forestsearch::mr_exp_forestsearch_ci
scope <- new.env(parent = environment(ci))
analyze <- get("analyze", envir = environment(ci))
environment(analyze) <- scope
scope$analyze <- analyze
environment(ci) <- scope
scope$mr_exp_native_reference <- function(args, observed_bank) {
  stop(errorCondition("Captured native search options", args = args, class = "captured_search"))
}
native_args <- function(method, ...) {
  tryCatch(ci(data.frame(), subgroup_method = method, ...),
           captured_search = function(e) e$args)
}
pool <- list(plan = "multisession", workers = 2L, show_message = FALSE)
for (method in c("dina", "grf")) {
  supplied <- native_args(method, parallel_args = pool)
  default <- native_args(method)
  stopifnot(identical(supplied$parallel_args, pool), !("parallel_args" %in% names(default)),
            identical(default$subgroup_method, method), identical(supplied$subgroup_method, method))
}
cat("DINA and GRF new-data calls forward explicitly supplied settings and preserve omitted native defaults.\n")
