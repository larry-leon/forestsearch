# Compare the G2.2 outputs of two builds. Functions are compared as the
# marker "<function>"; fields recording timings or process IDs are excluded
# and listed. Everything else must be identical().
#   Rscript .../g2_compare_learners.R <ref.rds> <new.rds> <out.csv>
args <- commandArgs(TRUE)
a <- readRDS(args[1])$results; b <- readRDS(args[2])$results
excluded_pattern <- "(minutes|time_search|t\\.sofar|elapsed|seconds|timing|parallel_dispatch|pid)"
diffs <- character()
walk <- function(x, y, path) {
  if (is.function(x) && is.function(y)) return(invisible())
  if (is.environment(x) && is.environment(y)) return(invisible())
  ax <- attributes(x); ay <- attributes(y)
  if (is.list(x) && is.list(y) && !is.data.frame(x)) {
    if (!identical(names(x), names(y)) || length(x) != length(y)) {
      diffs <<- c(diffs, paste0(path, " [names/length]")); return(invisible())
    }
    for (i in seq_along(x)) walk(x[[i]], y[[i]], paste0(path, "$", if (is.null(names(x))) i else names(x)[i]))
    for (nm in setdiff(union(names(ax), names(ay)), c("names")))
      if (!identical(ax[[nm]], ay[[nm]])) walk(ax[[nm]], ay[[nm]], paste0(path, "@", nm))
    return(invisible())
  }
  if (!identical(x, y)) {
    if (!is.null(ax) || !is.null(ay)) {
      xs <- x; ys <- y; attributes(xs) <- NULL; attributes(ys) <- NULL
      if (identical(xs, ys)) {
        for (nm in union(names(ax), names(ay)))
          if (!identical(ax[[nm]], ay[[nm]])) walk(ax[[nm]], ay[[nm]], paste0(path, "@", nm))
        return(invisible())
      }
    }
    diffs <<- c(diffs, path)
  }
}
for (m in names(a)) for (k in names(a[[m]])) walk(a[[m]][[k]], b[[m]][[k]], paste0(m, "/", k))
excluded <- grepl(excluded_pattern, diffs)
res <- data.frame(path = diffs, excluded = excluded, stringsAsFactors = FALSE)
write.csv(res, args[3], row.names = FALSE)
cat("differing leaves:", length(diffs), "; excluded (timing/process id):", sum(excluded), "\n")
print(res)
cat(if (!any(!excluded)) "G2.2 PASS\n" else "G2.2 FAIL\n")
