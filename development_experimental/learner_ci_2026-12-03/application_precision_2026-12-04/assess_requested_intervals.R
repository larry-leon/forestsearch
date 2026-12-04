# Run from the forestsearch repository root. Reads completed chains and writes
# only the versioned assessment directory. No learner or multiplier evaluation.
study <- "development_experimental/learner_ci_2026-12-03/application_precision_2026-12-04"
src <- "development_experimental/mr_exp_application_precision.R"
source(src)
input <- file.path(study, "results")
out <- file.path(input, "requested_interval_v01")
read_table <- function(name) read.csv(file.path(input, name), na.strings = c("", "NA"))
file_sha <- function(path) digest::digest(file = path, algo = "sha256")
write_table <- function(x, name) {
  dir.create(out, showWarnings = FALSE)
  tmp <- tempfile(tmpdir = out)
  on.exit(unlink(tmp))
  write.csv(x, tmp, row.names = FALSE, na = "")
  stopifnot(file.rename(tmp, file.path(out, name)))
}

chains <- read_table("chains.csv")
reporting <- read_table("final_intervals.csv")
streams <- read_table("stream_manifest.csv")
fits <- c("DINA", "GRF")
native <- setNames(lapply(fits, function(f) readRDS(file.path(input, paste0("final_", f, ".rds")))), fits)
fields <- c("lower_95", "upper_95", "lower_95_two_sided", "upper_95_two_sided")
cfg <- mr_exp_precision_ladder()
stopifnot(nrow(chains) == 384L, nrow(reporting) == 16L, nrow(streams) == 54L,
          !anyDuplicated(streams$state), all(chains$rep %in% 1:8), all(reporting$rep == 9L))

# Compare original working-scale numbers allowing only CSV rounding. Match
# by explicit target/method keys even when the row orders happen to agree.
measure <- c("estimate", fields, "ordinary_se", "observed_usable", "usable_roots")
check_chain <- function(record, csv) {
  k <- function(x) paste(x$target, x$method)
  stopifnot(nrow(record) == nrow(csv), !anyDuplicated(k(record)), setequal(k(record), k(csv)))
  csv <- csv[match(k(record), k(csv)), ]
  a <- as.matrix(record[measure])
  b <- as.matrix(csv[measure])
  stopifnot(identical(unname(is.finite(a)), unname(is.finite(b))),
            max(abs(a - b), na.rm = TRUE) < 1e-11)
}

# Recreate the *original* checkpoint signatures from the provenance embedded
# in the published reporting RDS, recorded stream states and original sizes.
# A review copy only needs tracked files. When the historical scratch record
# exists locally, additionally compare its contents and key with this record.
keys <- unique(rbind(chains[c("fit", "rung", "rep")], reporting[c("fit", "rung", "rep")]))
keys <- keys[order(keys$fit, keys$rung, keys$rep), ]
stopifnot(nrow(keys) == 50L)
verified_on_disk <- logical(nrow(keys))
for (i in seq_len(nrow(keys))) {
  id <- keys$fit[i]
  r <- keys$rung[i]
  j <- keys$rep[i]
  saved <- native[[id]]
  s <- streams[streams$fit == id & streams$rep == j, ]
  role <- if (j == 9L) "reporting" else "diagnostic"
  stopifnot(all(s$role == role), identical(s$component, c("observed", "star", "inner")))
  states <- setNames(lapply(strsplit(s$state, " ", fixed = TRUE), as.integer), s$component)
  row <- cfg[cfg$rung == r, , drop = FALSE]
  original <- saved$computed_with
  stopifnot(length(original$commit) == 1L, length(original$key) == 1L)
  key <- digest::digest(list(provenance = original$provenance, sizes = row, streams = states,
                             rep = j), algo = "sha256", serializeVersion = 2L)
  record <- if (j == 9L) reporting else chains
  record <- record[record$fit == id & record$rung == r & record$rep == j, ]
  stopifnot(nrow(record) == 8L, all(record$observed_draws == row$observed),
            all(record$outer_draws == row$outer), all(record$inner_draws == row$inner))
  if (j == 9L) {
    stopifnot(identical(key, original$key), identical(states, saved$streams),
              identical(r, saved$reporting_rung))
    check_chain(saved$intervals, record)
  }
  historic <- file.path("dev/scratch/application_precision_20261204", id, r,
                        sprintf("%02d-%s.rds", j, key))
  if (file.exists(historic)) {
    checkpoint <- readRDS(historic)
    stopifnot(identical(checkpoint$key, key))
    check_chain(checkpoint$intervals, record)
    verified_on_disk[i] <- TRUE
  }
  keys$role[i] <- role
  keys$computation_commit[i] <- original$commit
  keys$original_checkpoint_key[i] <- key
  keys$observed[i] <- row$observed
  keys$parents[i] <- row$outer
  keys$shared_inner[i] <- row$inner
  keys$master_seed[i] <- unique(s$master_seed)
  keys$stream_group[i] <- unique(s$stream_group)
  keys$observed_stream[i] <- s$state[1L]
  keys$parent_stream[i] <- s$state[2L]
  keys$inner_stream[i] <- s$state[3L]
}
stopifnot(!anyDuplicated(keys$original_checkpoint_key))

requests <- c("lower", "upper", "two-sided")
assessments <- setNames(lapply(requests, function(request)
  mr_exp_assess_interval(chains, request, final_intervals = reporting)), requests)
collect <- function(field) do.call(rbind, unname(lapply(assessments, "[[", field)))
ends <- collect("endpoint_precision")
intervals <- collect("interval_assessment")
decisions <- collect("decisions")
final <- collect("final_intervals")

# Check every endpoint/rung/target/method independently from individual rows.
# The previous rung is aligned by repetition, never by endpoint rank.
old <- rbind(cbind(endpoint = "lower_95", read_table("precision.csv")),
             read_table("other_endpoint_precision.csv"))
key_columns <- c("fit", "target", "method", "rung", "endpoint")
group_key <- function(df) do.call(paste, c(df[key_columns], sep = "|"))
stopifnot(nrow(ends) == 192L, !anyDuplicated(group_key(ends)), !anyDuplicated(group_key(old)),
          setequal(group_key(ends), group_key(old)))
old <- old[match(group_key(ends), group_key(old)), ]
metrics <- c("attempted", "available", "ordinary_se", "endpoint_mean", "endpoint_sd",
             "endpoint_min", "endpoint_max", "sd_ratio", "paired_n", "change", "paired_se", "change_ratio")
errors <- matrix(0, nrow(ends), 2L)
for (i in seq_len(nrow(ends))) {
  row <- ends[i, ]
  v <- chains[chains$fit == row$fit & chains$method == row$method & chains$target == row$target, ]
  current <- v[v$rung == row$rung, ]
  prev <- switch(row$rung, A = NA_character_, B = "A", C = "B")
  previous <- v[v$rung %in% prev, ]
  stopifnot(setequal(current$rep, 1:8), !anyDuplicated(current$rep), length(unique(v$ordinary_se)) == 1L)
  field <- row$endpoint
  raw <- current[[field]]
  x <- raw[is.finite(raw)]
  changes <- raw - previous[[field]][match(current$rep, previous$rep)]
  change <- changes[is.finite(changes)]
  s <- v$ordinary_se[1L]
  # These 192 historical cells have complete endpoints. A has no previous rung.
  stopifnot(length(x) == 8L, length(change) == if (row$rung == "A") 0L else 8L)
  avg_change <- if (length(change)) mean(change) else NA_real_
  paired_se <- if (length(change)) sd(change) / sqrt(length(change)) else NA_real_
  ref <- c(nrow(current), length(x), s, mean(x), sd(x), min(x), max(x), sd(x) / s,
           length(change), avg_change, paired_se, avg_change / s)
  expected <- if (!length(change)) "baseline only" else if (sd(x) <= 0.05 * s &&
    abs(avg_change) <= 0.05 * s) "met" else "above target"
  stopifnot(identical(row$status, expected), identical(old$status[i], expected))
  for (j in 1:2) {
    z <- as.numeric((if (j == 1L) ends else old)[i, metrics])
    stopifnot(identical(is.finite(z), is.finite(ref)))
    errors[i, j] <- max(abs(z - ref), na.rm = TRUE)
  }
}
stopifnot(max(errors) < 1e-11)
for (i in seq_len(nrow(intervals))) {
  r <- intervals[i, ]
  subs <- ends[ends$fit == r$fit & ends$rung == r$rung & ends$target == r$target &
               ends$method == r$method & ends$requested_interval == r$requested_interval, ]
  expected <- if (r$rung == "A") "baseline only" else if (all(subs$status == "met")) "met" else "above target"
  stopifnot(nrow(subs) == if (r$requested_interval == "two-sided") 2L else 1L,
            identical(r$status, expected), r$available == 8L, r$paired_n == if (r$rung == "A") 0L else 8L)
}
stopifnot(nrow(decisions) == 6L, all(decisions$reporting_rung == "C"),
          all(decisions$diagnostics_complete), nrow(final) == 48L,
          all(final$requested_available))
for (req in requests) for (id in fits) {
  fresh <- final[final$requested_interval == req & final$fit == id, ]
  stopifnot(all(fresh$rung == native[[id]]$reporting_rung), all(fresh$rep == 9L))
  check_chain(native[[id]]$intervals, fresh)
}

# Record inference and assessment sources distinctly. The Git SHA of the
# original run was saved with its fit; the SHA-256 hashes below identify the
# assessment implementation independently of later report/delivery commits.
input_names <- c("chains.csv", "final_intervals.csv", "precision.csv", "other_endpoint_precision.csv",
                 "stream_manifest.csv", "fit_manifest.csv", "final_DINA.rds", "final_GRF.rds")
paths <- c(file.path(input, input_names), src, file.path(study, "assess_requested_intervals.R"))
provenance <- data.frame(role = c(rep("existing records", length(input_names)), rep("assessment code", 2L)),
                         path = paths, sha256 = unname(vapply(paths, file_sha, "")))
old_src <- native$DINA$computed_with$provenance$source_sha256
stopifnot(identical(old_src, native$GRF$computed_with$provenance$source_sha256))
provenance <- rbind(provenance, data.frame(role = "original inference code",
                                          path = names(old_src), sha256 = unname(old_src)))
write_table(ends, "endpoints.csv")
write_table(intervals, "intervals.csv")
write_table(decisions, "decisions.csv")
write_table(final, "reporting_intervals.csv")
write_table(keys, "original_chains.csv")
write_table(provenance, "provenance.csv")
cat(sprintf(paste0("Verified %d endpoint cells against the individual records and prior summaries ",
                   "(absolute differences %.3g and %.3g).\n"), nrow(ends), max(errors[, 1L]), max(errors[, 2L])))
cat(sprintf("Reconstructed %d original checkpoint identities; %d locally present originals compared.\n",
            nrow(keys), sum(verified_on_disk)))
print(decisions, row.names = FALSE)
