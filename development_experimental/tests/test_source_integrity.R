#!/usr/bin/env Rscript
# Verify the frozen package R/ source baseline and experimental name isolation.
# Run from the repository root: Rscript development_experimental/tests/test_source_integrity.R

baseline <- "ee6d47854a86a604992689471a72f95cff67e1b5"
manifest <- "development_experimental/tests/legacy_R_SHA256_ee6d4785.txt"
stopifnot(file.exists(manifest), dir.exists("R"))

manifest_lines <- readLines(manifest, warn = FALSE)
parsed <- regexec("^([0-9a-f]{64})  (R/.*)$", manifest_lines)
parts <- regmatches(manifest_lines, parsed)
if (!length(parts) || any(lengths(parts) != 3L)) stop("Malformed SHA-256 manifest")
manifest_hash <- vapply(parts, `[[`, character(1), 2L)
manifest_path <- vapply(parts, `[[`, character(1), 3L)
if (anyDuplicated(manifest_path)) stop("Duplicate path in baseline manifest")

baseline_paths <- system2("git", c("ls-tree", "-r", "--name-only", baseline, "--", "R"),
                          stdout = TRUE)
if (!identical(sort(manifest_path), sort(baseline_paths))) {
  stop("Manifest path set differs from baseline R/ tree")
}

sha_file <- function(path) unname(tools::sha256sum(path))
for (i in seq_along(manifest_path)) {
  path <- manifest_path[[i]]
  if (!file.exists(path)) stop("Missing baseline source: ", path)
  if (!identical(sha_file(path), manifest_hash[[i]])) {
    stop("Working-tree source differs from baseline: ", path)
  }
  object <- paste0(baseline, ":", path)
  # Git's content hash is checked by fetching the blob bytes to a temporary file.
  tmp <- tempfile()
  status <- system2("git", c("show", object), stdout = tmp)
  if (status != 0L || !identical(sha_file(tmp), manifest_hash[[i]])) {
    unlink(tmp)
    stop("Manifest does not match baseline object: ", path)
  }
  unlink(tmp)
}

current_R <- list.files("R", pattern = "\\.R$", recursive = TRUE,
                        full.names = FALSE)
new_R <- setdiff(file.path("R", current_R), manifest_path)
allowed_new <- grepl("^R/mr_exp_[A-Za-z0-9_.-]*\\.R$", new_R) |
  grepl("^R/experimental/mr_exp_[A-Za-z0-9_.-]*\\.R$", new_R)
if (any(!allowed_new)) stop("Unexpected new R/ source(s): ", paste(new_R[!allowed_new], collapse = ", "))

function_names <- function(files) {
  names_out <- character()
  for (f in files) {
    expr <- parse(f, keep.source = FALSE)
    for (node in as.list(expr)) {
      if (is.call(node) && identical(node[[1L]], as.name("<-")) &&
          length(node) >= 3L && is.symbol(node[[2L]]) &&
          is.call(node[[3L]]) && identical(node[[3L]][[1L]], as.name("function"))) {
        names_out <- c(names_out, as.character(node[[2L]]))
      }
    }
  }
  unique(names_out)
}
legacy_functions <- function_names(baseline_paths)
namespace_lines <- readLines("NAMESPACE", warn = FALSE)
exports <- sub("^export\\((.*)\\)$", "\\1", grep("^export\\(", namespace_lines, value = TRUE))
experimental_files <- list.files("development_experimental/mr_exp", pattern = "\\.R$",
                                 full.names = TRUE)
experimental_functions <- function_names(experimental_files)
if (length(experimental_functions) && any(!grepl("^mr_exp_", experimental_functions))) {
  stop("Experimental function does not use mr_exp_ prefix")
}
collisions <- intersect(experimental_functions, c(legacy_functions, exports))
if (length(collisions)) stop("Experimental namespace collision(s): ", paste(collisions, collapse = ", "))

cat(sprintf("PASS: %d frozen R sources match baseline %s\n", length(manifest_path), baseline))
cat(sprintf("PASS: %d new R/ source(s) meet the explicit mr_exp_ allowlist\n", length(new_R)))
cat(sprintf("PASS: %d experimental function(s); no legacy/export collision\n", length(experimental_functions)))
