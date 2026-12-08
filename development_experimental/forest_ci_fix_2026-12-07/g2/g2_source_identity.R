# Effect of the change on the DINA/GRF precision workflow's recorded source
# identity (mr_exp_precision_source_identity()), reference build vs new build.
#   Rscript .../g2_source_identity.R <reference library> <new library> <out.csv>
args <- commandArgs(TRUE)
get_id <- function(lib) {
  out <- tempfile(fileext = ".rds")
  code <- sprintf('library(forestsearch, lib.loc = "%s"); saveRDS(forestsearch:::mr_exp_precision_source_identity(), "%s")', lib, out)
  system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(code)))
  readRDS(out)
}
a <- get_id(normalizePath(args[1])); b <- get_id(normalizePath(args[2]))
keys <- union(names(a), names(b))
res <- data.frame(entry = keys, reference = unname(a[keys]), new = unname(b[keys]),
                  stringsAsFactors = FALSE)
res$changed <- is.na(res$reference) | is.na(res$new) | res$reference != res$new
write.csv(res, args[3], row.names = FALSE)
print(res[, c("entry", "changed")])
