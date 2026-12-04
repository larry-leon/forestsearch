# Constructed records exercise scoring arithmetic only. They are never supplied
# to the production exporter or used as additional trials.
study <- "development_experimental/learner_table1_2026-12-03"
source(file.path(study, "aggregate.R"))
scoring_check <- local({
  x <- expand.grid(k = table1_gaps, replicate_id = seq_len(5L),
                   learner = table1_learners, target = table1_targets, method = table1_methods,
                   KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  id <- x$replicate_id
  x$selection <- c("g1", "g2", "other", "none", "error")[id]
  x$n_selected <- c(60L,100L,400L,0L,0L)[id]
  x$n_target <- ifelse(id > 3L, 0L, ifelse(x$target == "selected", x$n_selected, 400L - x$n_selected))
  x$truth <- ifelse(x$target == "selected", c(4,5,8,NA,NA)[id], 2)
  x$unadjusted <- ifelse(x$target == "selected", c(5,6,NA,NA,NA)[id], 3)
  x$mr <- ifelse(x$target == "selected", c(4.5,5.5,8,NA,NA)[id], 2.5)
  lower <- rbind(c(4,3,4.2,4), c(6,5,4,NA), c(NA,7,8,NA), rep(NA_real_,4), rep(NA_real_,4))
  x$lower_95 <- ifelse(x$target == "selected", lower[cbind(id, match(x$method, table1_methods))], 2)
  # The second and third gaps have deliberately different coverage.
  x$lower_95[x$k > 0L] <- x$lower_95[x$k > 0L] + 10
  for (name in c("truth","unadjusted","mr","lower_95")) x[x$n_target == 0L, name] <- NA_real_
  x$reason <- ifelse(is.finite(x$lower_95), NA_character_,
                     ifelse(id == 5L, "Example error", "Example missing lower bound"))
  x$available <- FALSE
  x$lower_95_two_sided <- 999
  # Row order is immaterial and the general two-sided availability flag is ignored.
  totals <- table1_summarise(x[rev(seq_len(nrow(x))), ], final = FALSE)
  z <- totals$summary
  rows <- function(metric) z[z$learner == "GRF" & z$target == "selected" & z$k == 0 &
                               z$metric == metric, , drop = FALSE]
  sel <- totals$selection
  stopifnot(all(sel$n_attempted == 5), all(sel$n_selected == 3), all(sel$n_none == 1),
            all(sel$n_error == 1), all(sel$n_other == 1), all(sel$n_g1 == 1),
            all(sel$n_g2 == 1), all(sel$mean_selected_size == (60+100+400)/3))
  stopifnot(all(rows("selection_probability")$estimate == 20),
            all(rows("selection_probability")$n_valid == 5),
            all.equal(rows("bias")$estimate, c(1, 1/3)),
            identical(rows("bias")$n_valid, c(2L,3L)),
            all.equal(rows("lower_coverage")$estimate, 100*c(.5,1,2/3,1)),
            identical(rows("lower_coverage")$n_valid, c(2L,3L,3L,1L)),
            all.equal(rows("lower_coverage")$mcse[1], 100*sqrt(.5*.5/2)),
            all.equal(rows("lower_distance")$estimate, c(.5,1.5,1.4,1)),
            identical(rows("lower_distance")$n_valid, c(2L,2L,2L,1L)),
            all(z$estimate[z$k == 1L & z$metric == "lower_coverage"] == 0),
            all(z$estimate[z$k == 1L & z$metric == "lower_distance"] < 0))
  af <- totals$availability
  af <- subset(af, k == 0 & learner == "GRF" & target == "selected" & method == "Calibrated IJ")
  stopifnot(af$n_finite_lower == 3L, af$n_coverage == 3L, af$n_covered == 2L, af$n_distance == 2L)
  comp <- subset(totals$availability, k == 0 & learner == "GRF" & target == "complement")
  stopifnot(all(comp$n_finite_truth == 2), all(comp$n_coverage == 2), all(comp$n_covered == 2))
  missing <- totals$nonreturns
  count <- with(missing, tapply(n, list(k,learner,target,metric,method), sum))
  for (i in which(z$n_nonreturn > 0L)) {
    r <- z[i, ]
    stopifnot(count[as.character(r$k),r$learner,r$target,r$metric,r$method] == r$n_nonreturn)
  }
  is_error <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
  stopifnot(is_error(table1_summarise(x, final = TRUE)),
            is_error(table1_summarise(rbind(x[-1L, ],x[2L, ]), final = FALSE)),
            any(grepl("| Unadjusted | 1.0 |", table1_fragment(z, "GRF"), fixed = TRUE)))
  temp <- tempfile(fileext = ".csv")
  on.exit(unlink(temp))
  table1_write_csv(z, temp)
  stopifnot(identical(read.csv(temp)$estimate, z$estimate))
  TRUE
})
cat("PASS: membership categories, gap separation, both targets, one-sided inclusive coverage,\n",
    "signed distances, metric-specific denominators, nonreturn reasons, MCSE, formatting,\n",
    "double-precision CSV, duplicate rejection and incomplete-campaign guard.\n", sep = "")
