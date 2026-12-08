# Installed resource lookup. The development compatibility loader supplies the
# checkout resource directory when it sources the same functions directly.
mr_exp_resource_dir <- function() {
  system.file("mr-exp", package = "forestsearch", mustWork = TRUE)
}

# Compare the installed numerical definitions with the function identities
# captured from the reviewed source files. This permits reuse of the actual
# historical keys only when the corresponding executable definitions match.
mr_exp_precision_source_identity <- function() {
  directory <- mr_exp_resource_dir()
  path <- file.path(directory, "source-identity.csv")
  manifest <- utils::read.csv(path, stringsAsFactors = FALSE)
  engine <- environment(mr_exp_forestsearch_ci)
  installed <- vapply(strsplit(manifest$functions, " ", fixed = TRUE), function(names) {
    # The private engine inherits its native and precision bindings from the
    # package namespace and contains the CI and replay functions themselves.
    scope <- if (startsWith(names[1L], ".fs_") || startsWith(names[1L], "fs_"))
      asNamespace("forestsearch") else engine
    mr_exp_function_digest(mget(names, envir = scope, inherits = TRUE))
  }, "")
  modules <- startsWith(manifest$path, "development_experimental/mr_exp/")
  files <- basename(manifest$path[modules])
  shipped <- vapply(files, function(f)
    digest::digest(file = file.path(directory, f), algo = "sha256"), "", USE.NAMES = FALSE)
  if (identical(installed, manifest$body_sha256) && identical(shipped, manifest$source_sha256[modules]))
    return(stats::setNames(manifest$source_sha256, manifest$path))
  # A different implementation gets a fresh identity. Existing checkpoint keys
  # then fail the directory preflight before any new bank is generated.
  c(stats::setNames(installed, paste0("installed definitions: ", manifest$path)),
    stats::setNames(shipped, paste0("shipped source: ", files)))
}

mr_exp_function_digest <- function(functions) {
  definitions <- lapply(functions, function(f) {
    f <- utils::removeSource(f)
    list(formals(f), body(f))
  })
  digest::digest(definitions, algo = "sha256", serializeVersion = 2L)
}

mr_exp_assessment_identity <- function() {
  mr_exp_function_digest(list(endpoints = mr_exp_precision_endpoints,
                              precision = mr_exp_precision_summary,
                              assessment = mr_exp_assess_interval))
}
