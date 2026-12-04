# Reconstruct the *existing configuration check* fits, once, before evaluating
# precision. Run from the repository root. Existing cache files are read only.
Sys.setenv("_R_CHECK_LIMIT_CORES_" = "TRUE", OPENBLAS_NUM_THREADS = "1",
           OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
pkgload::load_all(".", quiet = TRUE)
source("development_experimental/mr_exp_forestsearch_ci.R")
campaign <- "development_experimental/learner_table1_2026-12-03"
study <- "development_experimental/learner_ci_2026-12-03/application_precision_2026-12-04"
source(file.path(campaign, "trial.R"))
original <- read.csv(file.path(campaign, "results/configuration_check.csv"))
dir.create(file.path(study, "inputs"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(study, "results"), recursive = TRUE, showWarnings = FALSE)
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(112623L)
data_stream <- .Random.seed
data <- learner_table1_generate(0L, data_stream)$observed

fingerprint <- function(x) digest::digest(x, algo = "sha256", serializeVersion = 2L)
manifest <- lapply(c("DINA", "GRF"), function(learner) {
  seeds <- learner_table1_seeds(0L, 1L, learner)
  args <- learner_table1_args(data, learner, seeds)
  path <- file.path(study, "inputs", paste0(learner, ".rds"))
  if (file.exists(path)) {
    wrapper <- readRDS(path)
  } else {
    wrapper <- do.call(mr_exp_forestsearch_ci, args)
    # The selector closure retains the calibration call environment. Its
    # coefficients, subject influences and frozen native options are already
    # present in the saved objects; storing the closure would archive banks.
    wrapper$calibration$selector <- NULL
    tmp <- tempfile(pattern = paste0(".", learner), tmpdir = dirname(path))
    saveRDS(wrapper, tmp, compress = "gzip")
    stopifnot(file.rename(tmp, path))
  }
  A <- wrapper$analysis
  C <- wrapper$calibration$fit
  record <- original[original$learner == learner, , drop = FALSE]
  stopifnot(nrow(record) == 1L,
            identical(wrapper$subject_id, as.character(data$id)),
            identical(wrapper$members$selected, which(data$X1 == 1L)),
            identical(wrapper$members$complement, which(data$X1 == 0L)),
            identical(C$subject_id, wrapper$subject_id),
            identical(rownames(C$Psi), wrapper$subject_id),
            identical(C$log_scale, FALSE),
            length(C$labels) == record$family_rows,
            length(unique(lapply(C$candidates, sort))) == record$distinct_memberships,
            min(C$sizes) == record$min_native_size,
            all(wrapper$calibration$bank_sizes == c(2000L, 500L, 500L)),
            all(wrapper$calibration$bank_seeds == seeds[c(2L, 3L, 3L)]),
            all(is.finite(wrapper$intervals$lower_95)),
            identical(A$args_call_all$df.analysis[, names(data)], data))
  if (learner == "DINA") {
    coords <- read.csv(paste0("development_experimental/dina_analytic_2026-12-04/",
                              "followup/results/native_root_coordinates.csv"))
    stopifnot(all.equal(unname(c(C$beta_sub, C$beta_comp)), coords$center, tolerance = 1e-12),
              all.equal(unname(sqrt(colSums(C$Psi^2))), coords$ordinary_scale,
                        tolerance = 1e-12))
  }
  data.frame(learner, data_seed = 112623L, data_stream = paste(data_stream, collapse = " "),
             fit_seed = seeds[1L], original_observed_seed = seeds[2L],
             original_calibration_seed = seeds[3L], n = nrow(data),
             selected_rule = A$mr_inference$selected_label,
             selected_n = length(wrapper$members$selected),
             complement_n = length(wrapper$members$complement),
             ordered_rows = length(C$labels), distinct_memberships = record$distinct_memberships,
             data_sha256 = fingerprint(data), subject_order_sha256 = fingerprint(C$subject_id),
             family_sha256 = fingerprint(C$candidates), clinical_sha256 = fingerprint(C),
             cache_bytes_sha256 = digest::digest(file = path, algo = "sha256"),
             R_version = R.version$version.string,
             forestsearch_version = as.character(packageVersion("forestsearch")),
             grf_version = as.character(packageVersion("grf")))
})
write.csv(do.call(rbind, manifest), file.path(study, "results/fit_manifest.csv"),
          row.names = FALSE)
