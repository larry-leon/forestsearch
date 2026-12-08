# Gate G2.1 / V5 (adapted from exact_forest_replay_2026-12-07/g1/g1_identity.R only so
# that it reads the engine from the new build: environment(mr_exp_forestsearch_ci)).
# Original header: the 12 moved functions in a built library versus the d7273caf
# module files (git show d7273caf:inst/mr-exp/<module>.R, sys.source with
# keep.source = FALSE). Usage, from the repository root:
#   Rscript development_experimental/forest_ci_fix_2026-12-07/g2/g2_identity.R <library> <out.csv>
args <- commandArgs(TRUE)
lib <- normalizePath(args[1]); out <- args[2]
.libPaths(c(lib, .libPaths()))
ns <- environment(get("mr_exp_forestsearch_ci", envir = asNamespace(loadNamespace("forestsearch", lib.loc = lib))))
stopifnot(startsWith(normalizePath(find.package("forestsearch")), lib))
modules <- c(mr_exp_mr_calibration = "mr_exp_mr_calibration_validate_bank mr_exp_mr_calibration_quantile",
  mr_exp_blocked_calibration = paste("mr_exp_block_ij mr_exp_replay_coordinates mr_exp_replay_select",
    "mr_exp_calibration_bank mr_exp_dispatch_calibration mr_exp_calibration_parents",
    "mr_exp_ordinary_roots mr_exp_ordinary_quantiles mr_exp_ordinary_limits"),
  mr_exp_forest_identifier = "mr_exp_observed_replay_state")
allowed_old <- "calculate <- environment(forestsearch::mr_exp_forestsearch_ci)$mr_exp_calibration_parents"
allowed_new <- "calculate <- utils::getFromNamespace(\"mr_exp_calibration_parents\", \"forestsearch\")"
rows <- list()
for (m in names(modules)) {
  f <- tempfile(fileext = ".R")
  writeLines(system2("git", c("show", paste0("d7273caf:inst/mr-exp/", m, ".R")), stdout = TRUE), f)
  ref <- new.env()
  sys.source(f, envir = ref, keep.source = FALSE)
  for (fn in strsplit(modules[[m]], " ")[[1]]) {
    a <- get(fn, envir = ns, inherits = FALSE); b <- get(fn, envir = ref, inherits = FALSE)
    same_formals <- identical(formals(a), formals(b))
    same_body <- identical(body(a), body(b))
    da <- deparse(body(a), width.cutoff = 500L); db <- deparse(body(b), width.cutoff = 500L)
    nd <- if (length(da) == length(db)) which(da != db) else NA_integer_
    only_allowed <- FALSE
    if (!same_body && fn == "mr_exp_dispatch_calibration" && length(nd) == 1L && !is.na(nd)) {
      # The permitted line: substitute it into the reference body and require identity.
      fixed <- db; fixed[nd] <- sub(allowed_old, allowed_new, db[nd], fixed = TRUE)
      only_allowed <- trimws(db[nd]) == allowed_old && trimws(da[nd]) == allowed_new &&
        identical(body(a), str2lang(paste(fixed, collapse = "\n")))
    }
    rows[[length(rows) + 1L]] <- data.frame(module = m, fn = fn, formals_identical = same_formals,
      body_identical = same_body, differing_deparsed_lines = if (same_body) 0L else length(nd),
      difference_is_permitted_line = only_allowed,
      pass = same_formals && (same_body || only_allowed), stringsAsFactors = FALSE)
  }
}
res <- do.call(rbind, rows)
write.csv(res, out, row.names = FALSE)
print(res[, -1])
cat(if (all(res$pass) && nrow(res) == 12L) "G2.1 identity PASS\n" else "G2.1 identity FAIL\n")
