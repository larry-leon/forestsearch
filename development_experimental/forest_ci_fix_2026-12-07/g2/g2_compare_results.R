# Gate G2.1 / V5: compare the saved outputs of
# development_experimental/exact_forest_replay_2026-12-07/g1/g1_results.R (run unchanged)
# from the reference build and the new build with identical(), no tolerance.
#   Rscript development_experimental/forest_ci_fix_2026-12-07/g2/g2_compare_results.R <ref.rds> <new.rds> <out.csv>
args <- commandArgs(TRUE)
a <- readRDS(args[1]); b <- readRDS(args[2])
rows <- lapply(names(a$results), function(nm) data.frame(fixture = nm,
  identical = identical(a$results[[nm]], b$results[[nm]]), stringsAsFactors = FALSE))
res <- do.call(rbind, rows)
res <- rbind(res, data.frame(fixture = c("family_size_survival", "parallel_equals_sequential"),
  identical = c(identical(a$family_size_survival, b$family_size_survival),
                identical(a$parallel_equals_sequential, b$parallel_equals_sequential))))
res$reference_library <- a$library; res$new_library <- b$library
res$reference_worker_library <- a$worker_library; res$new_worker_library <- b$worker_library
res$parallel_equals_sequential_new <- paste(b$parallel_equals_sequential, collapse = "/")
write.csv(res, args[3], row.names = FALSE)
print(res[, c("fixture", "identical")])
cat(if (all(res$identical) && all(b$parallel_equals_sequential)) "G2.1 results PASS\n" else "G2.1 results FAIL\n")
