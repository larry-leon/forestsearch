# Single fixed-bank GBSG application. "inspect" only reads the saved result.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
here <- dirname(normalizePath(sub("^--file=", "", file_arg)))
forest <- dirname(here)
root <- normalizePath(file.path(forest, "../../../.."))
args <- commandArgs(TRUE)
mode <- if (length(args)) match.arg(args, c("run", "inspect")) else "inspect"
output <- file.path(here, "forest_fixed.rds")
if (mode == "inspect" || file.exists(output)) {
  x <- readRDS(output)
  print(x$bank_sizes)
  print(x$intervals, row.names = FALSE)
  quit(save = "no")
}
.libPaths(c(file.path(root, "dev/scratch/package_api_20261204/lib"), .libPaths()))
library(forestsearch)
source(file.path(forest, "forest_replay.R"))
manifest <- read.csv(file.path(forest, "results/clinical_manifest.csv"))
sha <- function(p) digest::digest(file = p, algo = "sha256")
clinical_file <- file.path(forest, "inputs/clinical.rds")
stopifnot(identical(sha(clinical_file), manifest$clinical_rds_sha256),
          identical(sha(file.path(forest, "inputs/forest.rds")), manifest$native_rds_sha256),
          identical(sha(file.path(forest, "forest_replay.R")), manifest$adapter_sha256),
          identical(sha(file.path(forest, "forest_winners.cpp")), manifest$selector_sha256),
          identical(sha(file.path(find.package("forestsearch"), "R/forestsearch.rdb")), manifest$native_package_sha256))
fixed <- readRDS(clinical_file)
x <- fixed$context
fit <- fixed$original_fit
mr <- fit$mr_inference
sizes <- c(observed = 5000L, parents = 1000L, shared_inner = 500L)
seed <- 8316951L
stopifnot(identical(fit$args_call_all$sg_focus, "maxeffCons"),
          identical(mr$settings$draws, sizes[["observed"]]),
          identical(seed, x$mr_inference_args$seed),
          identical(mr$settings$reselection, "maxeff"),
          identical(mr$settings$multiplier, "gaussian"),
          identical(mr$ij_residual, "two_term"))
# Ordinary saved-fit calibration, using the validated forest selector binding.
# The stored native center, usable counts and IJ scale are complete, so no
# observed bank or observed MR refresh is needed.
engine <- environment(forestsearch::mr_exp_forestsearch_ci)
routine <- engine$mr_exp_native_calibration
scope <- new.env(parent = environment(routine))
scope$mr_exp_native_learner_selector <- function(fit, admission, settings, neighborhood) {
  stopifnot(identical(settings$reselection, "maxeff"))
  forest_mr_selector(fit, admission, x$digits)
}
environment(routine) <- scope
start <- proc.time()
banks <- engine$make_banks(fixed$subject_id, list(), sizes[["parents"]], sizes[["shared_inner"]], seed)
cal <- do.call(routine, c(x[c("df","candidates","selected_members","spec","admission",
                             "effect_neighborhood","mr_inference_args")], banks,
                          list(mr = mr, clinical_fit = fixed$clinical, include_complement = TRUE,
                               subject_id = fixed$subject_id, observed_bank = NULL)))
duration <- proc.time() - start
ordinary <- engine$mr_exp_native_intervals(fit, x$spec, fixed$members,
                                           native_reason = NULL, fixed_ordinary = fixed$ordinary)
results <- list(intervals = engine$combine_intervals(ordinary, cal$intervals),
                native_mr = mr[c("selected_label","settings","selection_bias","fixed_bias","debiased")],
                parent_counts = cal$parent_counts, states = cal$states,
                bank_sizes = sizes, seed = seed, ij_scale_source = cal$ij_scale_source,
                bank_sha256 = vapply(banks, digest::digest, "", algo = "sha256", serializeVersion = 2L),
                elapsed_seconds = unname(duration["elapsed"]),
                cpu_seconds = sum(duration[c("user.self","sys.self")]),
                clinical_input_sha256 = manifest$clinical_rds_sha256,
                package_code_sha256 = manifest$native_package_sha256,
                selector_sha256 = manifest$selector_sha256)
tmp <- tempfile(".single-", tmpdir = here)
saveRDS(results, tmp)
stopifnot(!file.exists(output), file.rename(tmp, output))
print(results$intervals)
print(results$elapsed_seconds)
