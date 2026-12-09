# Block D: invariance and reproducibility on 30 identified Block B trials
# (n = 500, thresholds 0.90 / 0.80, baseline censoring, the first 15 identified
# per pool by trial ID). Usage: Rscript .../blockD.R <cap-epoch>
#   D1 repeat: the same call twice (sequential).
#   D2 workers: calibration (and the search) with parallel_args multisession 1, 8, 30.
#   D3 row order: three random row permutations of the data, every bank permuted
#      to the same subject order.
# Fields excluded from identical(): names matching TIMING_RE (process IDs and
# timings) and, for D2 only, the recorded parallel_args (the configuration
# under test, not a result). Closures are compared by formals, body and the
# selector's parameter list P; other environments are not compared.
source("development_experimental/forest_ci_stress_2026-12-08/common.R")
argv <- commandArgs(trailingOnly = TRUE)
DEADLINE <- as.POSIXct(as.numeric(argv[1]), origin = "1970-01-01")
OUT <- file.path(HERE, "results", "D"); dir.create(file.path(OUT, "runs"), recursive = TRUE, showWarnings = FALSE)
DGMS <- list(h10 = read_dgm("h10"), h15 = read_dgm("h15"))
TIMING_RE <- "minutes|seconds|timing|elapsed|pid|parallel_dispatch|^time$|^time_search$|secs"

b <- data.table::fread(file.path(HERE, "results", "B", "B_analyses.csv"))
b <- b[n == 500 & thresholds == "0.90/0.80" & cens == "base" & m1_extra == FALSE & identified %in% TRUE]
pick <- rbind(b[pool == "h10"][order(id)][1:15], b[pool == "h15"][order(id)][1:15])
stopifnot(nrow(pick) == 30L, !anyNA(pick$id))
utils::write.csv(pick[, .(pool, id, winner, winner_size)], file.path(OUT, "D_trials.csv"), row.names = FALSE)

# Worker check: multisession workers load the build under test.
future::plan(future::multisession, workers = 2L)
wl <- future::value(future::future(normalizePath(find.package("forestsearch"))))
future::plan(future::sequential)
if (!startsWith(wl, LIB)) infra_fail("multisession worker loads forestsearch from ", wl)
writeLines(sprintf("multisession worker loads forestsearch from %s", wl), file.path(OUT, "D_worker_check.txt"))

sanitize <- function(x, drop_re) {
  if (is.function(x)) {
    env <- environment(x)
    return(list(.formals = formals(x), .body = deparse(body(x)),
                .P = if (!is.null(env) && exists("P", envir = env, inherits = FALSE)) sanitize(get("P", env), drop_re) else NULL))
  }
  if (is.environment(x)) return("<environment>")
  if (is.data.frame(x)) {
    # Column by column; data.table's .internal.selfref pointer is not compared.
    cols <- as.list(x)
    keep <- !grepl(drop_re, names(cols))
    return(list(.class = class(x), .row.names = attr(as.data.frame(x), "row.names"),
                .columns = lapply(cols[keep], sanitize, drop_re = drop_re)))
  }
  if (is.list(x)) {
    at <- attributes(x)
    nm <- names(x)
    keep <- if (is.null(nm)) rep(TRUE, length(x)) else !grepl(drop_re, nm)
    y <- lapply(x[keep], sanitize, drop_re = drop_re)
    if (!is.null(at)) {
      at <- at[!grepl(drop_re, names(at))]
      at$names <- names(y)
      if (!is.null(at$row.names) && is.data.frame(x)) at$row.names <- at$row.names
      attributes(y) <- at
    }
    return(y)
  }
  at <- attributes(x)
  if (!is.null(at)) attributes(x) <- at[!grepl(drop_re, names(at))]
  x
}
diff_paths <- function(x, y, path = "") {
  if (identical(x, y)) return(character())
  if (is.list(x) && is.list(y) && !is.data.frame(x) && length(x) == length(y) && identical(names(x), names(y))) {
    nm <- names(x); if (is.null(nm)) nm <- as.character(seq_along(x))
    out <- unlist(lapply(seq_along(x), function(i) diff_paths(x[[i]], y[[i]], paste0(path, "$", nm[i]))))
    if (!length(out)) out <- paste0(path, " (attributes)")
    return(out)
  }
  if (is.data.frame(x) && is.data.frame(y) && identical(names(x), names(y)) && nrow(x) == nrow(y)) {
    out <- unlist(lapply(names(x), function(i) if (!identical(x[[i]], y[[i]])) paste0(path, "$", i)))
    if (!length(out)) out <- paste0(path, " (attributes)")
    return(out)
  }
  path
}
max_num_diff <- function(x, y) {
  # Largest absolute numeric difference over leaves that differ (diagnostic).
  if (is.numeric(x) && is.numeric(y) && length(x) == length(y)) {
    d <- abs(as.numeric(x) - as.numeric(y)); d <- d[is.finite(d)]
    return(if (length(d)) max(d) else 0)
  }
  if (is.list(x) && is.list(y) && length(x) == length(y)) {
    v <- vapply(seq_along(x), function(i) max_num_diff(x[[i]], y[[i]]), 0)
    return(if (length(v)) max(v) else 0)
  }
  0
}
compare <- function(r1, r2, drop_re) {
  a <- sanitize(unclass(r1), drop_re); b <- sanitize(unclass(r2), drop_re)
  p <- diff_paths(a, b)
  list(identical = identical(a, b), paths = paste(utils::head(p, 12), collapse = "; "), n_paths = length(p),
       max_abs = if (length(p)) max_num_diff(a, b) else 0)
}
run_one <- function(pool, id, parallel_args = SEQ, perm = NULL) {
  cs <- trial_case(DGMS[[pool]], id, 0.90, 0.80)
  banks <- make_banks(cs$bank_seed, nrow(cs$df))
  if (!is.null(perm)) {
    cs$df <- cs$df[perm, ]; rownames(cs$df) <- NULL
    banks <- lapply(banks, function(m) m[perm, , drop = FALSE])
  }
  t0 <- proc.time()[[3]]
  res <- suppressMessages(suppressWarnings(run_route(cs, banks, parallel_args)))
  six <- six_procedures(res, banks$star)
  list(res = res, six = six, ids = as.character(cs$df$id[res$members$selected]), secs = proc.time()[[3]] - t0)
}
safe <- function(expr) tryCatch(expr, error = function(e) list(error = conditionMessage(e)))

one_trial_seq <- function(i) {
  if (Sys.time() > DEADLINE) return(NULL)
  pool <- pick$pool[i]; id <- pick$id[i]
  f <- file.path(OUT, "runs", sprintf("D13_%s_%d.rds", pool, id))
  if (file.exists(f)) return(readRDS(f))
  r1 <- safe(run_one(pool, id)); r2 <- safe(run_one(pool, id))
  rows <- list()
  if (is.null(r1$error) && is.null(r2$error)) {
    cmp <- compare(r1$res, r2$res, TIMING_RE)
    rows$D1 <- data.frame(check = "D1 repeat", pool = pool, id = id, variant = "run 2 vs run 1", identical = cmp$identical,
                          n_paths = cmp$n_paths, paths = cmp$paths, max_abs_diff = cmp$max_abs, same_members = identical(r1$ids, r2$ids),
                          max_rel_diff = NA_real_, error = NA_character_, secs = r2$secs, stringsAsFactors = FALSE)
  } else rows$D1 <- data.frame(check = "D1 repeat", pool = pool, id = id, variant = "run 2 vs run 1", error = paste(r1$error, r2$error))
  # D3: three permutations, seed 2026120800 + id.
  for (k in 1:3) {
    set.seed(2026120800L + id * 3L + k, kind = "Mersenne-Twister")
    perm <- sample.int(500L)
    rp <- safe(run_one(pool, id, perm = perm))
    if (!is.null(rp$error) || !is.null(r1$error)) {
      rows[[paste0("D3_", k)]] <- data.frame(check = "D3 row order", pool = pool, id = id, variant = paste("permutation", k),
                                             error = paste(rp$error, r1$error))
      next
    }
    m <- match(paste(r1$six$target, r1$six$method), paste(rp$six$target, rp$six$method))
    cols <- c("estimate", "lower_95", "upper_95", "lower_95_two_sided", "upper_95_two_sided")
    rel <- sapply(cols, function(cc) { a <- r1$six[[cc]]; b <- rp$six[[cc]][m]; abs(a - b) / pmax(abs(a), 1e-300) })
    rel[!is.finite(rel)] <- NA
    rows[[paste0("D3_", k)]] <- data.frame(check = "D3 row order", pool = pool, id = id, variant = paste("permutation", k),
      identical = NA, n_paths = NA, paths = NA, max_abs_diff = max(abs(as.matrix(r1$six[, cols]) - as.matrix(rp$six[m, cols])), na.rm = TRUE),
      same_members = identical(sort(r1$ids), sort(rp$ids)), max_rel_diff = max(rel, na.rm = TRUE),
      error = NA_character_, secs = rp$secs, stringsAsFactors = FALSE)
  }
  out <- data.table::rbindlist(rows, fill = TRUE)
  saveRDS(list(rows = out, ref = r1), f)
  list(rows = out, ref = r1)
}
one_trial_workers <- function(i, w, ref) {
  if (Sys.time() > DEADLINE) return(NULL)
  pool <- pick$pool[i]; id <- pick$id[i]
  f <- file.path(OUT, "runs", sprintf("D2_w%d_%s_%d.rds", w, pool, id))
  if (file.exists(f)) return(readRDS(f))
  pa <- list(plan = "multisession", workers = w, show_message = FALSE)
  r <- safe(run_one(pool, id, parallel_args = pa))
  out <- if (!is.null(r$error) || !is.null(ref$error)) {
    data.frame(check = "D2 workers", pool = pool, id = id, variant = sprintf("%d workers vs sequential", w), error = paste(r$error, ref$error))
  } else {
    cmp <- compare(ref$res, r$res, paste0(TIMING_RE, "|parallel_args"))
    data.frame(check = "D2 workers", pool = pool, id = id, variant = sprintf("%d workers vs sequential", w), identical = cmp$identical,
               n_paths = cmp$n_paths, paths = cmp$paths, max_abs_diff = cmp$max_abs, same_members = identical(ref$ids, r$ids),
               max_rel_diff = NA_real_, error = NA_character_, secs = r$secs, stringsAsFactors = FALSE)
  }
  saveRDS(out, f)
  out
}

t0 <- Sys.time()
seqres <- parallel::mclapply(seq_len(30), one_trial_seq, mc.cores = 30L, mc.preschedule = FALSE)
cat(sprintf("[%s] D1/D3 done\n", format(Sys.time())))
refs <- lapply(seqres, function(x) if (is.null(x)) list(error = "not run") else x$ref)
d2 <- list()
for (w in c(1L, 8L, 30L)) {
  conc <- max(1L, floor(60L / w)); conc <- min(conc, 30L)
  d2[[as.character(w)]] <- parallel::mclapply(seq_len(30), function(i) one_trial_workers(i, w, refs[[i]]),
                                              mc.cores = conc, mc.preschedule = FALSE)
  cat(sprintf("[%s] D2 %d workers done\n", format(Sys.time()), w))
}
all <- data.table::rbindlist(c(lapply(Filter(Negate(is.null), seqres), `[[`, "rows"),
                               unlist(lapply(d2, function(z) Filter(Negate(is.null), z)), recursive = FALSE)), fill = TRUE)
utils::write.csv(all, file.path(OUT, "D_results.csv"), row.names = FALSE)
cat(sprintf("Block D wall-clock: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))),
    file = file.path(OUT, "D_timing.txt"), append = TRUE)
print(all[, .(runs = .N, identical = sum(identical %in% TRUE), same_members = sum(same_members %in% TRUE),
              errors = sum(!is.na(error)), max_abs = suppressWarnings(max(max_abs_diff, na.rm = TRUE)),
              max_rel = suppressWarnings(max(max_rel_diff, na.rm = TRUE))), by = .(check, variant)])
