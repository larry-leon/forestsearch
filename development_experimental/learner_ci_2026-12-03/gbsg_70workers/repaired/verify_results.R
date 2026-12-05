# Read saved v02 records only. Run from the repository checkout after the analysis.
# Rscript --vanilla repaired/verify_results.R [results_directory]
args <- commandArgs(TRUE)
stopifnot(length(args) <= 1L)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
out <- if (length(args)) normalizePath(args[[1L]]) else file.path(here, "results")
study <- dirname(here)
v01 <- "a486e923"
v01_paths <- c("results", paste0("REPORT_GBSG_three_methods_70workers_v01.", c("qmd", "pdf", "zip")))
stopifnot(system2("git", c("-C", shQuote(study), "diff", "--quiet", v01, "--", v01_paths)) == 0L)
cat("The tracked v01 records and report files match commit", v01, "\n")

targets <- c("selected", "complement")
methods <- c("Naive unadjusted", "Original normal MR-IJ", "calibrated_ordinary", "calibrated_ij")
expected <- as.vector(outer(targets, methods, paste))
trial <- survival::gbsg
agree <- function(a, b) {
  stopifnot(length(a) == length(b), all(is.finite(a)), all(is.finite(b)),
            all(abs(a - b) <= 1e-11))
}
for (tag in c("forest", "DINA", "GRF")) {
  folder <- file.path(out, tag)
  tab <- function(name) read.csv(file.path(folder, name), stringsAsFactors = FALSE)
  run <- tab("run.csv")
  record <- readRDS(file.path(folder, "numerical.rds"))
  rows <- tab("intervals.csv")
  saved <- record$intervals
  keys <- paste(rows$target, rows$method)
  stopifnot(nrow(rows) == 8L, setequal(keys, expected), !anyDuplicated(keys),
            identical(keys, paste(saved$target, saved$method)))
  if (anyNA(rows$available) || !all(rows$available)) {
    bad <- which(is.na(rows$available) | !rows$available)
    stop(tag, " incomplete: ", paste(keys[bad], rows$reason[bad], collapse = "; "))
  }
  for (field in c("estimate", "lower_95_two_sided", "upper_95_two_sided"))
    agree(rows[[field]], saved[[field]])
  stopifnot(all(is.na(rows$reason) | !nzchar(rows$reason)),
            all(rows$lower_95_two_sided <= rows$upper_95_two_sided))

  mr <- record$native_mr
  stopifnot(nrow(run) == 1L, run$method == tag, nzchar(run$selected_rule),
            run$seed == 8316951L, run$requested_workers == 70L, run$elapsed_seconds > 0,
            identical(mr$log_scale, TRUE), mr$settings$multiplier == "gaussian",
            mr$ij_residual == "two_term", mr$settings$draws == 5000L,
            all(unlist(run[c("observed", "parents", "inner")]) == c(5000L, 1000L, 500L)),
            identical(as.integer(record$bank_sizes[c("observed", "outer", "inner")]),
                      c(5000L, 1000L, 500L)))
  dispatch <- tab("dispatch.csv")
  info <- attr(record$states, "parallel_dispatch")
  by_worker <- table(dispatch$pid)
  stopifnot(nrow(record$states) == 1000L, identical(dispatch$parent, seq_len(1000L)),
            identical(info$plan, "multisession"), identical(info$worker_pid, dispatch$pid),
            identical(info$coordinator_pid, run$coordinator_pid),
            all(dispatch$pid > 0L & dispatch$pid != run$coordinator_pid),
            identical(as.integer(info$pool_size), 70L), identical(as.integer(run$pool_size), 70L),
            length(by_worker) >= 1L, length(by_worker) <= 70L, run$workers == length(by_worker),
            min(by_worker) == run$min_parents, max(by_worker) == run$max_parents)

  membership <- tab("membership.csv")
  counts <- tab("counts.csv")
  stopifnot(identical(membership$id, seq_len(nrow(trial))),
            identical(as.character(record$subject_id), as.character(membership$id)),
            identical(which(membership$selected), sort(as.integer(record$members$selected))),
            identical(which(!membership$selected), sort(as.integer(record$members$complement))),
            nrow(counts) == 4L, sum(counts$subjects) == 686L, sum(counts$events) == 299L)
  parents <- tab("parent_counts.csv")
  for (target in targets) {
    ix <- record$members[[target]]
    for (arm in 0:1) {
      arm_ix <- ix[trial$hormon[ix] == arm]
      cell <- counts[counts$target == target & counts$hormon == arm, ]
      stopifnot(nrow(cell) == 1L, cell$subjects == length(arm_ix),
                cell$events == sum(trial$status[arm_ix]))
    }
    target_mr <- if (target == "selected") mr else mr$complement
    r <- rows[match(paste(target, methods), keys), ]
    hr_fields <- c("estimate", "lower_95_two_sided", "upper_95_two_sided")
    for (i in 1:2) {
      original <- if (i == 1L) target_mr$naive else target_mr$debiased
      agree(exp(as.numeric(r[i, hr_fields])), as.numeric(unlist(original[c("est", "lower", "upper")])))
    }
    agree(r$estimate[3:4], rep(r$estimate[2L], 2L))
    for (i in 3:4) {
      cell <- parents[parents$target == target & parents$method == r$method[i], ]
      finite <- sum(cell$Freq[cell$root_status == "finite root"])
      stopifnot(sum(cell$Freq) == 1000L, finite > 0L, r$usable_roots[i] == finite,
                r$outer_draws[i] == 1000L, r$observed_usable[i] == target_mr$debiased$ij_draws,
                r$observed_usable[i] > 0L, r$observed_usable[i] <= 5000L)
    }
  }
  cat(sprintf("%s: 8/8 available intervals, 70-worker pool, %d PIDs returned 1000 indexed parents, 500 shared inner draws, %.3f seconds\n",
              tag, length(by_worker), run$elapsed_seconds))
}
