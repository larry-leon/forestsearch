# Verify and collect the saved two-sided results. No fitting or calibration calls.
arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
here <- dirname(normalizePath(sub("^--file=", "", arg)))
forest <- dirname(here)
study <- dirname(forest)
root <- normalizePath(file.path(study, "../../.."))
read_table <- function(path) read.csv(path, stringsAsFactors = FALSE, na.strings = c("", "NA"))
sha <- function(path) digest::digest(file = path, algo = "sha256")
ledger <- read_table(file.path(forest, "results/v01_identity.csv"))
stopifnot(!anyDuplicated(ledger$path), length(unique(ledger$v01_commit)) == 1L,
          startsWith(ledger$v01_commit[1L], "971d0b69"),
          identical(unname(vapply(file.path(root, ledger$path), sha, "")), ledger$sha256))

method_names <- c("Naive unadjusted" = "Unadjusted", "Original normal MR-IJ" = "MR-IJ normal",
                  calibrated_ordinary = "calibrated ordinary", calibrated_ij = "calibrated IJ")
method_order <- unname(method_names)
key <- function(x) paste(x$target, x$method)
agree <- function(actual, expected) {
  stopifnot(identical(is.na(actual), is.na(expected)),
            all(abs(actual - expected) < 1e-12, na.rm = TRUE))
}
intervals <- function(x, id, rule, status, source) {
  method <- unname(method_names[x$method])
  stopifnot(!anyNA(method), !anyDuplicated(key(x)),
            setequal(key(data.frame(target = rep(c("selected", "complement"), each = 4L),
                                    method = names(method_names))), key(x)))
  ans <- data.frame(learner = id, selected_rule = rule, target = x$target, method,
                    log_estimate = x$estimate, log_lower = x$lower_95_two_sided,
                    log_upper = x$upper_95_two_sided, hr_estimate = exp(x$estimate),
                    hr_lower = exp(x$lower_95_two_sided), hr_upper = exp(x$upper_95_two_sided),
                    available = is.finite(x$lower_95_two_sided) & is.finite(x$upper_95_two_sided),
                    reason = x$reason, precision_status = status, observed_usable = x$observed_usable,
                    usable_roots = x$usable_roots, source)
  stopifnot(all(ans$available == x$available),
            all(ans$available | (!is.na(ans$reason) & nzchar(ans$reason))))
  ans[order(match(ans$target, c("selected", "complement")), match(ans$method, method_order)), ]
}

fixed <- readRDS(file.path(here, "forest_fixed.rds"))
manifest <- read_table(file.path(forest, "results/native_manifest.csv"))
fr <- intervals(fixed$intervals, "Forest search", manifest$selected_rule, "not assessed",
                "forest_v02/fixed/forest_fixed.rds")
native <- read_table(file.path(forest, "results/native_intervals.csv"))
idx <- match(key(native), key(fr))
stopifnot(length(idx) == 4L, !anyNA(idx), !anyDuplicated(idx))
for (col in c("log_estimate", "log_lower", "log_upper", "hr_estimate", "hr_lower", "hr_upper"))
  agree(fr[[col]][idx], native[[col]])
mr <- native[native$method == "MR-IJ normal", ]
for (method in c("calibrated ordinary", "calibrated IJ")) {
  selected <- fr$method == method
  agree(fr$log_estimate[selected], mr$log_estimate[match(fr$target[selected], mr$target)])
  agree(fr$hr_estimate[selected], mr$hr_estimate[match(fr$target[selected], mr$target)])
}
fr$observed_usable[idx] <- native$observed_usable

saved <- lapply(c("DINA","GRF"), function(id) {
  log_file <- file.path("results", id, "log_intervals.csv")
  x <- read_table(file.path(study, log_file))
  hr <- read_table(file.path(study, "results", id, "hr_intervals.csv"))
  stopifnot(all(x$rep == 9L & x$rung == "C" & x$requested_interval == "two-sided"),
            length(unique(hr$selected_rule)) == 1L, all(hr$measure == "HR"))
  out <- intervals(x, id, unique(hr$selected_rule), x$requested_precision_status, log_file)
  ix <- match(key(out), key(hr))
  stopifnot(!anyNA(ix), !anyDuplicated(ix), all(out$available == hr$requested_available[ix]),
            identical(out$precision_status, hr$precision_status[ix]))
  for (col in c("estimate", "lower", "upper")) {
    dst <- paste0("hr_", col)
    agree(out[[dst]], hr[[col]][ix])
    out[[dst]] <- hr[[col]][ix]
  }
  out
})
combined <- do.call(rbind, c(list(fr), saved))
counts <- rbind(read_table(file.path(forest, "results/native_arm_counts.csv")),
                read_table(file.path(study, "results/verified_arm_counts.csv")))
stopifnot(nrow(combined) == 24L, nrow(counts) == 12L,
          all(counts$target %in% c("selected", "complement")), all(counts$hormon %in% 0:1),
          !anyDuplicated(counts[c("learner","target","hormon")]),
          all(counts$events >= 0 & counts$events <= counts$subjects))
for (id in unique(counts$learner)) {
  tab <- counts[counts$learner == id, ]
  stopifnot(identical(as.integer(tapply(tab$subjects, tab$hormon, sum)), c(440L,246L)),
            identical(as.integer(tapply(tab$events, tab$hormon, sum)), c(205L,94L)))
}

publish <- function(rows, name) {
  tmp <- tempfile(tmpdir = here)
  on.exit(unlink(tmp))
  write.csv(rows, tmp, row.names = FALSE, na = "")
  target <- file.path(here, name)
  if (file.exists(target)) stopifnot(identical(sha(tmp), sha(target)))
  else stopifnot(file.rename(tmp, target))
}
publish(combined, "three_intervals.csv")
publish(counts, "arm_counts.csv")
cat("Verified", nrow(ledger), "v01 files,", nrow(combined), "intervals and", nrow(counts),
    "treatment-arm count records.\n")
