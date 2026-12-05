# From the forestsearch repository root, before any numerical precision run.
# Record the untouched v01 inputs/results and allocate independent forest streams.
study <- "development_experimental/learner_ci_2026-12-03/gbsg_application_2026-12-04"
out <- file.path(study, "forest_v02", "results")
stopifnot(dir.exists(out))
base <- "971d0b69"
tip <- system2("git", c("rev-parse", base), stdout = TRUE)
entries <- system2("git", c("ls-tree", "-r", tip, "--", study), stdout = TRUE)
paths <- sub("^.*\t", "", entries)
oid <- sub("^.* blob ([0-9a-f]+)\t.*$", "\\1", entries)
current <- system2("git", c("hash-object", paths), stdout = TRUE)
stopifnot(length(paths) > 0L, all(file.exists(paths)), identical(current, oid))
sha <- function(file) digest::digest(file = file, algo = "sha256")
write_once <- function(tbl, fname) {
  path <- file.path(out, fname)
  tmp <- tempfile(".reserve-", tmpdir = out)
  on.exit(unlink(tmp))
  write.csv(tbl, tmp, row.names = FALSE)
  if (file.exists(path)) stopifnot(identical(sha(tmp), sha(path)))
  else stopifnot(file.rename(tmp, path))
}
write_once(data.frame(path = paths, v01_commit = tip, git_blob = oid,
                      sha256 = unname(vapply(paths, sha, ""))), "v01_identity.csv")
area <- dirname(study)
ledgers <- list.files(area, pattern = "^stream_manifest\\.csv$", full.names = TRUE, recursive = TRUE)
ledgers <- ledgers[!startsWith(ledgers, paste0(study, "/forest_v02/"))]
past <- do.call(rbind, lapply(ledgers, function(p)
  read.csv(p)[c("master_seed", "stream_group", "state")]))
master <- 20261204L
group <- 9L
stopifnot(length(ledgers) >= 3L, !any(past$master_seed == master & past$stream_group == group))
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(master)
seed <- .Random.seed
for (i in seq_len(9L * (group - 1L))) seed <- parallel::nextRNGStream(seed)
plan <- vector("list", 9L)
for (rep in seq_len(9L)) {
  parent <- parallel::nextRNGSubStream(seed)
  states <- list(observed = seed, star = parent, inner = parallel::nextRNGSubStream(parent))
  plan[[rep]] <- data.frame(fit = "Forest", rep = rep,
    role = if (rep == 9L) "reporting" else "diagnostic", master_seed = master,
    stream_group = group, component = names(states),
    state = unname(vapply(states, paste, collapse = " ", FUN.VALUE = "")))
  seed <- parallel::nextRNGStream(seed)
}
plan <- do.call(rbind, plan)
stopifnot(!anyDuplicated(plan$state), !any(plan$state %in% past$state))
write_once(plan, "forest_streams.csv")
cat(length(paths), "v01 files match", tip, "\n",
    nrow(plan), "distinct forest stream states reserved in group", group,
    "after comparison with", nrow(past), "prior stream records.\n")
