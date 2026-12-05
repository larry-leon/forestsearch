# Verify completed files and compare with v02. This script never calls an analysis function.
args <- commandArgs(TRUE)
stopifnot(length(args) <= 1L)
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
here <- dirname(normalizePath(sub("^--file=", "", file_arg)))
out <- normalizePath(if (length(args)) args[[1L]] else file.path(here, "results"))
previous <- file.path(dirname(here), "gbsg_70workers", "repaired")
tags <- c("forest", "DINA", "GRF")
stopifnot(all(file.exists(file.path(out, tags, "numerical.rds"))))
provenance <- read.csv(file.path(out, "provenance.csv"), stringsAsFactors = FALSE)
stopifnot(identical(provenance$entry_point, "forestsearch::mr_exp_forestsearch_ci"))

# The existing v02 verifier checks raw target identities/counts against survival::gbsg,
# both log-HR limits against the saved result, native HR parity, usable roots,
# bank sizes, pool size and the complete indexed parent-PID ledger.
status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla",
                  shQuote(file.path(previous, "verify_results.R")), shQuote(out)))
if (status != 0L) stop("Saved application verification failed.")

comparison <- lapply(tags, function(tag) {
  read_record <- function(base, file) read.csv(file.path(base, tag, file), stringsAsFactors = FALSE)
  old_results <- file.path(previous, "results")
  new <- read_record(out, "intervals.csv")
  old <- read_record(old_results, "intervals.csv")
  key <- function(d) paste(d$target, d$method)
  stopifnot(!anyDuplicated(key(old)), setequal(key(new), key(old)))
  old <- old[match(key(new), key(old)), ]
  run <- read_record(out, "run.csv")
  prior <- read_record(old_results, "run.csv")
  data.frame(
    identifier = tag, target = new$target, method = new$method,
    same_rule = identical(run$selected_rule, prior$selected_rule),
    same_membership = identical(read_record(out, "membership.csv"),
                                read_record(old_results, "membership.csv")),
    same_ordered_family = identical(run$family_sha256, prior$family_sha256),
    available = new$available, v02_available = old$available,
    estimate_hr = exp(new$estimate), v02_estimate_hr = exp(old$estimate),
    lower_hr = exp(new$lower_95_two_sided), v02_lower_hr = exp(old$lower_95_two_sided),
    upper_hr = exp(new$upper_95_two_sided), v02_upper_hr = exp(old$upper_95_two_sided))
})
comparison <- do.call(rbind, comparison)
utils::write.csv(comparison, file.path(out, "comparison_v02.csv"), row.names = FALSE)
for (tag in tags) {
  rows <- comparison[comparison$identifier == tag, ]
  limits <- c(rows$lower_hr - rows$v02_lower_hr, rows$upper_hr - rows$v02_upper_hr)
  cat(sprintf("%s: same rule %s, membership %s, ordered family %s; maximum HR limit change %.12g\n",
      tag, all(rows$same_rule), all(rows$same_membership), all(rows$same_ordered_family),
      max(abs(limits))))
}
