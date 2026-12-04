# Display checks only. Run in a fresh R process outside the checkout.
# Rscript --vanilla check_display.R ISOLATED_LIBRARY INPUT_STUDIES OUTPUT_CSV
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L, !dir.exists("development_experimental"))
lib <- normalizePath(args[1L])
studies <- normalizePath(args[2L])
.libPaths(c(lib, .libPaths()))
library(forestsearch)
stopifnot(dirname(find.package("forestsearch")) == lib, !"pkgload" %in% loadedNamespaces())

# These compact archived GLM records do not contain full fitted objects.
# Recreate only their display inputs using the outcome-to-measure settings
# from the original check_glm.R. The supplied estimates and limits are the
# saved working coefficients. No learner, clinical model or multiplier is run.
archive <- read.csv(file.path(studies, "results", "glm_checks.csv"))
measures <- c(binary = "OR", count = "IRR", continuous = "MD")
checks <- list()
for (learner in c("dina", "grf")) for (outcome in names(measures)) {
  rows <- archive[archive$learner == learner & archive$outcome == outcome, ]
  measure <- unname(measures[outcome])
  stopifnot(nrow(rows) == 4L, length(unique(rows$selected_rule)) == 1L)
  recorded <- structure(list(effect_measure = measure, subgroup_method = learner,
                             sg.harm = unique(rows$selected_rule)), class = "forestsearch")
  shown <- mr_exp_summary(list(analysis = recorded, intervals = rows))$intervals
  convert <- if (measure == "MD") identity else exp
  expected <- convert(as.matrix(rows[c("estimate", "lower_95_two_sided", "upper_95_two_sided")]))
  actual <- as.matrix(shown[c("estimate", "lower", "upper")])
  stopifnot(identical(unname(actual), unname(expected)), identical(shown$requested_available, rows$available),
            all(shown$measure == measure), all(shown$precision_status == "not assessed"))
  checks[[length(checks) + 1L]] <- data.frame(check = "Archived GLM display", learner, measure,
                                              values = length(actual), maximum_error = max(abs(actual - expected)))
}

# Both archived studies use the same learner identifiers. A mislabeled
# continuous fit must not supply the effect scale for the Cox reporting rows.
cox <- file.path(studies, "cox_application_2026-12-04")
continuous <- file.path(studies, "application_precision_2026-12-04")
read_table <- function(name) read.csv(file.path(cox, "results", paste0(name, ".csv")))
diagnostic <- read_table("chains")
reporting <- read_table("final_intervals")
assessment <- mr_exp_assess_interval(diagnostic[diagnostic$fit == "DINA", ], "two-sided",
                                     reporting[reporting$fit == "DINA", ])
wrong_fit <- readRDS(file.path(continuous, "inputs", "DINA.rds"))
reason <- tryCatch({
  mr_exp_summary(assessment, fits = list(DINA = wrong_fit))
  ""
}, error = conditionMessage)
stopifnot(grepl("disagree with the saved unadjusted estimate", reason, fixed = TRUE))
checks[[length(checks) + 1L]] <- data.frame(check = "Mismatched external metadata rejected",
                                            learner = "dina", measure = "HR", values = 1L, maximum_error = 0)
out <- do.call(rbind, checks)
write.csv(out, args[3L], row.names = FALSE)
print(out, row.names = FALSE)
