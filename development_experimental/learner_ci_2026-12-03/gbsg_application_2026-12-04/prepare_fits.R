# From the checkout, limit numerical-library threading at process launch:
# env OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 \
#   _R_CHECK_LIMIT_CORES_=TRUE Rscript --vanilla path/to/prepare_fits.R DINA
# Repeat with GRF. The installed forest helper uses two forest threads here.
# The run driver uses these files without fitting either learner again.
gbsg_prepare_fit <- function(learner, root = getwd()) {
  stopifnot(learner %in% c("DINA", "GRF"))
  study <- file.path(root, "development_experimental/learner_ci_2026-12-03/gbsg_application_2026-12-04")
  archive <- file.path(root, "dev/scratch/gbsg_application_20261204/native_fits")
  for (d in c(archive, file.path(study, c("inputs", "results"))))
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  installed <- file.path(root, "dev/scratch/package_api_20261204/lib")
  if (dir.exists(installed)) .libPaths(c(installed, .libPaths()))
  stopifnot("mr_exp_forestsearch_ci" %in% getNamespaceExports("forestsearch"))
  digest_obj <- function(x) digest::digest(x, algo = "sha256", serializeVersion = 2L)
  digest_file <- function(p) digest::digest(file = p, algo = "sha256")
  atomic <- function(object, path, writer) {
    part <- tempfile(tmpdir = dirname(path)); on.exit(unlink(part))
    writer(object, part)
    if (file.exists(path) || !file.rename(part, path)) stop("Output collision at ", path)
  }
  article <- file.path(root, "vignettes/articles/gbsg-table1.qmd")
  df <- survival::gbsg
  df <- within(df, {
    id <- seq_len(nrow(df))
    time_months <- rfstime / 30.4375
    grade3 <- ifelse(grade == "3", 1, 0)
  })
  variables <- c("age", "meno", "size", "grade3", "nodes", "pgr", "er")
  stopifnot(nrow(df) == 686L, sum(df$status) == 299L, sum(df$hormon == 1) == 246L,
            all(df$hormon %in% 0:1), all(df$status %in% 0:1), !anyDuplicated(df$id),
            !anyNA(df[c("id", "time_months", "hormon", "status", variables)]))
  args <- list(df.analysis = df, outcome.name = "time_months", event.name = "status",
      treat.name = "hormon", id.name = "id", confounders.name = variables,
      is.RCT = TRUE, est.scale = "hr", seedit = 8316951L,
      conf.cont_jcuts = list(er = 10, pgr = 10), conf_force = c("er <= 0", "pgr <= 0"),
      n.min = 60, d0.min = 10, d1.min = 10, maxk = 2, hr.threshold = 1.00,
      stop_threshold = NULL, sg_focus = "eff", mr_inference = TRUE,
      mr_inference_args = list(ci_method = "ij", multiplier = "gaussian", draws = 5000L,
                               seed = 8316951L, include_complement = TRUE),
      quiet = TRUE, parallel_args = list(plan = "sequential"))
  learner_args <- switch(learner,
      DINA = list(subgroup_method = "dina", dina_select_statistic = "effect"),
      GRF = list(subgroup_method = "grf", grf_selection = "frontier",
                 grf_select_statistic = "effect", grf_depth = 2L, dmin.grf = 0.0))
  args <- c(args, learner_args)
  settings_hash <- digest_obj(args)
  pkg <- as.character(utils::packageVersion("forestsearch"))
  pkg_code <- digest_file(file.path(find.package("forestsearch"), "R", "forestsearch.rdb"))
  native_path <- file.path(archive, paste0(learner, ".rds"))
  if (!file.exists(native_path)) {
    RNGkind("Mersenne-Twister", "Inversion", "Rejection"); set.seed(args$seedit)
    start <- proc.time()[["elapsed"]]
    native <- do.call(forestsearch::forestsearch, args)
    gate <- list(analysis = native, elapsed = proc.time()[["elapsed"]] - start,
                 settings_sha256 = settings_hash, package_version = pkg,
                 package_code_sha256 = pkg_code)
    atomic(gate, native_path, saveRDS)
  } else gate <- readRDS(native_path)
  stopifnot(identical(gate$settings_sha256, settings_hash), identical(gate$package_code_sha256, pkg_code),
            identical(gate$package_version, pkg), inherits(gate$analysis, "forestsearch"))
  observed <- gate$analysis
  path <- file.path(study, "inputs", paste0(learner, ".rds"))
  controls <- list(outer_draws = 96L, inner_draws = 80L, seed = 711L)
  if (!file.exists(path)) {
    start <- proc.time()[["elapsed"]]
    wrapper <- forestsearch::mr_exp_forestsearch_ci(observed, calibration = controls)
    attr(wrapper, "initial_calibration_seconds") <- proc.time()[["elapsed"]] - start
    # The selector closure retains its call environment and banks; its complete
    # inputs and the unmodified native fit remain in the wrapper.
    wrapper$calibration$selector <- NULL
    atomic(wrapper, path, saveRDS)
  } else wrapper <- readRDS(path)
  stopifnot(identical(wrapper$analysis, observed),
            identical(wrapper$subject_id, as.character(df$id)))
  clinical <- wrapper$calibration$fit
  if (!is.null(clinical)) {
    stopifnot(identical(clinical$subject_id, wrapper$subject_id),
              identical(rownames(clinical$Psi), wrapper$subject_id), isTRUE(clinical$log_scale),
              all(vapply(clinical$candidates, function(m) all(m %in% seq_len(nrow(df))), logical(1))),
              identical(sort(as.integer(wrapper$members$complement)),
                        setdiff(seq_len(nrow(df)), wrapper$members$selected)))
  }
  record <- data.frame(learner = learner, rule = paste(observed$sg.harm, collapse = " & "),
      subjects = nrow(df), n_selected = length(wrapper$members$selected),
      n_complement = length(wrapper$members$complement), ordered_rows = length(clinical$labels),
      distinct_memberships = length(unique(lapply(clinical$candidates, sort))),
      native_seed = args$seedit, observed_seed = args$mr_inference_args$seed,
      observed_draws = args$mr_inference_args$draws, preparation_seed = controls$seed,
      preparation_parents = controls$outer_draws, preparation_inner = controls$inner_draws,
      native_seconds = gate$elapsed, clinical_preparation_seconds = attr(wrapper, "initial_calibration_seconds"),
      package = pkg, survival = as.character(utils::packageVersion("survival")),
      grf = as.character(utils::packageVersion("grf")), package_code_sha256 = pkg_code,
      article_sha256 = digest_file(article), settings_sha256 = settings_hash, data_sha256 = digest_obj(df),
      subjects_sha256 = digest_obj(wrapper$subject_id), native_file_sha256 = digest_file(native_path),
      family_sha256 = digest_obj(clinical$candidates), influence_sha256 = digest_obj(clinical$Psi),
      wrapper_file_sha256 = digest_file(path))
  manifest <- file.path(study, "results", paste0(learner, "_fit_manifest.csv"))
  writer <- function(x, path) write.csv(x, path, row.names = FALSE, na = "")
  if (file.exists(manifest)) {
    test <- tempfile(); on.exit(unlink(test), add = TRUE); writer(record, test)
    stopifnot(identical(digest_file(test), digest_file(manifest)))
  } else atomic(record, manifest, writer)
  print(record[c("learner", "rule", "n_selected", "n_complement", "ordered_rows", "native_seconds",
                 "clinical_preparation_seconds")], row.names = FALSE)
  invisible(wrapper)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  stopifnot(length(args) == 1L)
  gbsg_prepare_fit(args[1L])
}
