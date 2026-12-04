# From the forestsearch repository root, run this file with Rscript --vanilla.
# To reuse the two observed-data calls interactively, source this file.
learner_ci_examples <- function() {
  path <- "development_experimental/cox_s4_maxeffcons_pilot_2026-12-03/results/trial_01.rds"
  columns <- c("id", "y_sim", "event_sim", "treat_sim", "age", "pgr", "meno", "grade")
  trial <- readRDS(path)[seq_len(180L), columns]
  trial$age55 <- as.integer(trial$age >= 55)
  trial$pgr50 <- as.integer(trial$pgr >= 50)
  common <- list(df.analysis = trial, outcome_type = "survival", outcome.name = "y_sim",
                 event.name = "event_sim", treat.name = "treat_sim", id.name = "id",
                 sg_focus = "eff", hr.threshold = 1, quiet = TRUE,
                 parallel_args = list(plan = "sequential", workers = 1L, show_message = FALSE),
                 mr_inference_args = list(multiplier = "gaussian", seed = 144L, draws = 128L,
                                          ci_method = "ij", include_complement = TRUE))
  dina <- c(common, list(subgroup_method = "dina", confounders.name = c("age55", "pgr50"),
                        n.min = 25L, seedit = 87L,
                        dina_args = list(cens_type = "unknown", n_folds = 2L, max_depth = 2L)))
  grf <- c(common, list(subgroup_method = "grf", confounders.name = c("meno", "grade"),
                       n.min = 30L, dmin.grf = 0, frac.tau = .8, seedit = 227L,
                       grf_selection = "frontier", grf_select_statistic = "effect"))
  grf$hr.threshold <- .5
  list(dina = dina, grf = grf)
}

if (sys.nframe() == 0L) {
  Sys.setenv("_R_CHECK_LIMIT_CORES_" = "TRUE", OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
  pkgload::load_all(".", quiet = TRUE)
  source("development_experimental/mr_exp_forestsearch_ci.R")
  settings <- list(outer_draws = 96L, inner_draws = 80L, seed = 711L)
  for (args in learner_ci_examples()) {
    result <- do.call(mr_exp_forestsearch_ci, c(args, list(calibration = settings)))
    cat("\n", toupper(args$subgroup_method), " selected ",
        paste(result$analysis$sg.harm, collapse = " & "), " (", length(result$members$selected),
        " subjects). The induced complement contains the other ",
        length(result$members$complement), " subjects.\n", sep = "")
    cat(result$conditioning, "\n")
    print(result$intervals[, c("target", "method", "estimate", "lower_95_two_sided",
                               "upper_95_two_sided", "usable_roots", "outer_draws",
                               "available", "reason")], row.names = FALSE)
  }
}
