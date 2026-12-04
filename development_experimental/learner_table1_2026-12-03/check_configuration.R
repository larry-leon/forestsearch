# From the repository root, with the same thread environment as run.sh:
# OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 _R_CHECK_LIMIT_CORES_=TRUE Rscript development_experimental/learner_table1_2026-12-03/check_configuration.R
study <- "development_experimental/learner_table1_2026-12-03"
pkgload::load_all(".", quiet = TRUE)
source("development_experimental/mr_exp_forestsearch_ci.R")
source(file.path(study, "trial.R"))
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(112623L)
check_stream <- .Random.seed
for (k in -1:1) {
  trial <- learner_table1_generate(k, check_stream)
  d <- trial$observed
  arm_counts <- as.vector(table(interaction(d$X1, d$X2), d$A))
  stopifnot(identical(sort(arm_counts), rep(c(10L, 20L, 40L, 130L), each = 2L)),
            length(which(d$X1 == 1L)) == 60L, length(which(d$X2 == 1L)) == 100L,
            abs(mean(trial$gamma[d$X1 == 1L]) - (4 + sqrt(8) * max(k, 0))) < 1e-12,
            abs(mean(trial$gamma[d$X2 == 1L]) - (4 + sqrt(8) * max(-k, 0))) < 1e-12)
}
trial <- learner_table1_generate(0L, check_stream)
d <- trial$observed
thread_cap <- getFromNamespace(".fs_grf_num_threads", "forestsearch")()
stopifnot(thread_cap == 2L,
          all(Sys.getenv(c("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")) == "1"))
checks <- list()
for (learner in c("DINA", "GRF")) {
  args <- learner_table1_args(d, learner, learner_table1_seeds(0L, 1L, learner))
  tm <- system.time(result <- do.call(mr_exp_forestsearch_ci, args))
  fit <- result$calibration$fit
  a <- result$analysis
  tab <- learner_table1_score(result, trial, 0L, 1L, learner)
  memberships <- fit$candidates
  ids <- match(result$subject_id, d$id)
  selected <- ids[result$members$selected]
  members <- lapply(memberships, function(x) ids[x])
  contrast <- function(ix) {
    A <- d$A[ix]
    if (length(unique(A)) < 2L) return(NA_real_)
    mean(d$Y[ix][A == 1L]) - mean(d$Y[ix][A == 0L])
  }
  md <- vapply(members, contrast, numeric(1))
  ce <- vapply(members, function(x) contrast(setdiff(ids, x)), numeric(1))
  max_md_error <- max(abs(c(fit$beta_sub - md, fit$beta_comp - ce)), na.rm = TRUE)
  min_n <- min(lengths(members))
  g1 <- sum(vapply(members, setequal, logical(1), which(d$X1 == 1L)))
  g2 <- sum(vapply(members, setequal, logical(1), which(d$X2 == 1L)))
  source_names <- c("Naive unadjusted", "Original normal MR-IJ", "calibrated_ij", "calibrated_ordinary")
  rows <- match(paste(tab$target, rep(source_names, 2L)),
                paste(result$intervals$target, result$intervals$method))
  stopifnot(!anyNA(rows), all(is.finite(tab$lower_95)),
            identical(tab$lower_95, result$intervals$lower_95[rows]),
            all(tab$lower_95 != result$intervals$lower_95_two_sided[rows]),
            identical(unname(result$calibration$bank_sizes), c(2000L, 500L, 500L)),
            max_md_error < 1e-9, all(is.na(fit$beta_comp) == is.na(ce)),
            length(selected) > 0L, abs(contrast(selected) - max(md)) < 1e-10,
            min_n == 60L, g1 > 0L, g2 > 0L, length(members) > 2L,
            a$admission$effect_floor == 0, a$mr_inference$settings$reselection == "maxeff",
            all(tab$usable_roots[grepl("Calibrated", tab$method)] > 0L))
  cand <- a$grp.consistency$out_sg$candidates
  score_for_cut <- function(row, score, right_inclusive) {
    mask <- rep(TRUE, nrow(d))
    for (j in c("1", "2")) {
      variable <- row[[paste0("v", j)]]
      if (is.na(variable)) next
      x <- d[[variable]]
      cutoff <- row[[paste0("c", j)]]
      is_left <- row[[paste0("d", j)]] == "left"
      mask <- mask & (if (is_left) x <= cutoff else if (right_inclusive) x >= cutoff else x > cutoff)
    }
    mean(score[mask])
  }
  if (learner == "DINA") {
    dr <- a$dina_res
    score <- as.numeric(cbind(1, as.matrix(d[c("X1", "X2")])) %*% dr$coefficients)
    stopifnot(dr$n_folds == 2L, isTRUE(dr$cross_fitting), dr$family == "gaussian",
              all(cand$tau_hat >= 0))
    score_error <- max(abs(vapply(seq_len(nrow(cand)), function(i)
      score_for_cut(cand[i, ], score, TRUE), numeric(1)) - cand$tau_hat))
  } else {
    gr <- a$grf_res
    stopifnot(identical(as.numeric(gr$cs_forest$Y.orig), -d$Y),
              all(gr$cs_forest$W.hat == .5), gr$cs_forest[["_num_trees"]] == 2000L,
              gr$cs_forest$num.threads == thread_cap, gr$selection == "frontier")
    cand <- gr$candidates
    score <- gr$dr_scores[, 1L] - gr$dr_scores[, 2L]
    score_error <- max(abs(vapply(seq_len(nrow(cand)), function(i)
      score_for_cut(cand[i, ], score, FALSE), numeric(1)) - cand$effect))
  }
  stopifnot(is.finite(score_error), score_error < 1e-9)
  checks[[learner]] <- data.frame(learner, n = nrow(d), k = 0L, data_check_seed = 112623L,
    selected = tab$selection[1L], selected_n = length(selected), min_native_size = min_n,
    family_rows = length(members), distinct_memberships = length(unique(lapply(members, sort))),
    g1_rows = g1, g2_rows = g2, effect_floor = a$admission$effect_floor,
    max_raw_md_error = max_md_error, max_discovery_orientation_error = score_error,
    finite_selected_bounds = sum(is.finite(tab$lower_95[tab$target == "selected"])),
    finite_complement_bounds = sum(is.finite(tab$lower_95[tab$target == "complement"])),
    min_calibration_roots = min(tab$usable_roots, na.rm = TRUE), elapsed_seconds = unname(tm["elapsed"]))
}
settings <- c(sample_size = 400L, stratum_sizes = "20/40/80/260", treatment = "1:1 within stratum",
  outcome = "continuous MD; unmodified Y and A; adverse_outcome=TRUE", covariates = "X1/X2",
  subgroup_size_minimum = 60L, identifier = "maxeff", clinical_effect_floor = 0,
  DINA_discovery = "mean oriented tau >= 0 on each candidate",
  DINA_ranking = "clinical effect; native qualifying single cuts and depth-2 intersections",
  DINA_family = "n >= 60 including whole-cohort rules. Right cuts include equality.",
  DINA_cut_grid = "All unique single cutpoints. Depth-2 grid is 0.1 to 0.9 by 0.1, using all unique levels for these binary variables.",
  DINA_fit = "Gaussian identity; native logistic propensity and default linear baseline; 2-fold cross-fit",
  GRF_discovery = "global gate: at least one DR control-minus-treated score >= 0 on negated Y",
  GRF_ranking = "frontier with clinical-effect statistic; rank native size-qualified pool after gate opens",
  GRF_family = "60 <= n <= 399. Right cuts are strict. Individual DR-negative rules are eligible once the global gate opens.",
  GRF_cut_grid = "Type-7 quantiles. Single cutpoints at 0.1 to 0.9 by 0.1; paired cutpoints at 0.2, 0.4, 0.6, 0.8.",
  GRF_fit = "randomized trial with fixed propensity 0.5; tune_grf=FALSE; depth 2",
  GRF_trees = formals(grf::causal_forest)$num.trees,
  GRF_outcome_nuisance_trees = max(50, formals(grf::causal_forest)$num.trees / 4),
  GRF_causal_forest_defaults = "mtry=2, sample.fraction=0.5, min.node.size=5, honesty=TRUE, honesty.fraction=0.5, honesty.prune.leaves=TRUE, alpha=0.05, imbalance.penalty=0, stabilize.splits=TRUE, ci.group.size=2, compute.oob.predictions=TRUE. No clusters or sample weights.",
  GRF_threads = thread_cap,
  outer_trial = "sequential forestsearch; one BLAS/OMP/MKL thread", near_duplicate_pruning = "off",
  rng_data = "L'Ecuyer-CMRG/Inversion/Rejection seed 681203. Successive independent data streams sorted by replicate ID, then k=-1,0,1.",
  rng_fit_observed_calibration = "Index j=3*(replicate_id-1)+match(k,c(-1,0,1)). Distinct seeds 1000000+10*j+offset. DINA uses offsets 1/2/3, GRF 4/5/6 for fitting/observed/calibration respectively.",
  rng_layers = "Successive L'Ecuyer-CMRG substreams of the calibration seed for outer and inner. Both calibrated methods share all banks within learner.",
  draws_observed = 2000L, draws_outer = 500L, draws_inner = 500L, multiplier = "Gaussian",
  native_MR = "two-term MR and two-term normal IJ; conditional realized candidate family",
  interval_target = "one-sided 95% lower_95; induced complement included",
  forestsearch_version = as.character(packageVersion("forestsearch")),
  GRF_version = as.character(packageVersion("grf")),
  policytree_version = as.character(packageVersion("policytree")))
dest <- file.path(study, "results")
dir.create(dest, showWarnings = FALSE)
write.csv(do.call(rbind, checks), file.path(dest, "configuration_check.csv"), row.names = FALSE)
write.csv(data.frame(setting = names(settings), value = unname(settings)),
          file.path(dest, "production_settings.csv"), row.names = FALSE)
print(do.call(rbind, checks), row.names = FALSE)
