# Where does the native identifier return no subgroup? (Phase 1 item 6, for the
# L2 analyses that identified nothing.)
# Usage, from the repository root:
#   Rscript development_experimental/learner_replay_check_2026-12-08/diag_noid.R
#
# Runs the installed native forestsearch() (MR off: identification does not use
# MR) as a scoped copy whose enclosure records the return values of the native
# discovery and clinical stages. The wrappers call the native functions
# unchanged and only keep a copy of what they return. The namespace is not altered.
HERE <- "development_experimental/learner_replay_check_2026-12-08"
source_lines <- readLines(file.path(HERE, "check.R"))
# Reuse check.R's data and settings definitions (everything before "# Helpers").
end <- grep("^# Helpers", source_lines)[1] - 2L
argv_save <- commandArgs
eval(parse(text = sub("^argv <- .*", "argv <- c(\"probe\")", source_lines[seq_len(end)])))

recorder <- function() {
  scope <- new.env(parent = ns)
  rec <- new.env(parent = emptyenv())
  copy <- function(name) { f <- get(name, envir = ns, inherits = FALSE); environment(f) <- scope; f }
  for (nm in c(".forestsearch_dina_select", ".forestsearch_grf_select")) assign(nm, copy(nm), envir = scope)
  wrap <- function(name, field) {
    f <- get(name, envir = ns, inherits = FALSE)
    function(...) { v <- f(...); assign(field, v, envir = rec); v }
  }
  scope$dina_subgroup <- wrap("dina_subgroup", "discovery")
  scope$.dina_reselect_on_effect <- wrap(".dina_reselect_on_effect", "clinical")
  scope$grf.subg.harm.survival <- wrap("grf.subg.harm.survival", "discovery")
  scope$.grf_reselect_on_effect <- wrap(".grf_reselect_on_effect", "clinical")
  list(search = copy("forestsearch"), rec = rec)
}

cases <- list()
for (st in c("h10", "h15")) {
  ids <- if (st == "h10") 10001:10010 else 20001:20010
  for (id in ids) for (lr in c("DINA", "GRF")) cases[[length(cases) + 1L]] <- list(st = st, id = id, lr = lr)
}
summ <- read.csv(file.path(HERE, "results", "L2_summary.csv"), stringsAsFactors = FALSE)
noid <- summ$analysis[!summ$native_identified]
cases <- Filter(function(cs) sprintf("%s_%d_%s", cs$st, cs$id, cs$lr) %in% noid, cases)

one <- function(cs) {
  df <- make_trial(read_dgm(cs$st), cs$id)
  a <- trial_settings(cs$id)[[cs$lr]]
  a$mr_inference <- FALSE; a$mr_inference_args <- NULL
  a$df.analysis <- df
  a$parallel_args <- list(plan = "sequential", workers = 1L, show_message = FALSE)
  r <- recorder()
  fit <- suppressMessages(do.call(r$search, a))
  d <- r$rec$discovery; c <- r$rec$clinical
  out <- data.frame(analysis = sprintf("%s_%d_%s", cs$st, cs$id, cs$lr), stringsAsFactors = FALSE)
  out$identified <- any(fit$grp.consistency$sg.harm.id == 1L)
  if (cs$lr == "DINA") {
    out$discovery_found <- isTRUE(d$found)
    out$discovery_qualifying <- if (is.null(d$n_candidates_qualifying)) NA else d$n_candidates_qualifying
    out$discovery_searched <- if (is.null(d$n_candidates_searched)) NA else d$n_candidates_searched
    out$clinical_ran <- !is.null(c)
    out$clinical_scored <- if (is.null(c)) NA else sum(is.finite(c$candidates$sel_effect))
    out$clinical_admitted <- if (is.null(c) || is.null(c$admitted_n)) NA else c$admitted_n
    out$clinical_max_effect_link <- if (is.null(c)) NA else max(c$candidates$sel_effect, na.rm = TRUE)
  } else {
    out$discovery_found <- !is.null(d$sg_def) && length(d$sg_def$conjunctions) > 0L
    out$discovery_qualifying <- if (is.null(d$candidates)) 0L else nrow(d$candidates)
    out$discovery_max_dr_effect <- if (is.null(d$candidates)) NA else max(d$candidates$effect)
    out$clinical_ran <- !is.null(c)
    out$clinical_scored <- if (is.null(c)) NA else sum(is.finite(c$candidates$sel_effect))
    out$clinical_admitted <- if (is.null(c) || is.null(c$admitted_n)) NA else c$admitted_n
    out$clinical_max_effect_link <- if (is.null(c)) NA else max(c$candidates$sel_effect, na.rm = TRUE)
  }
  out$stage <- if (!out$discovery_found) "discovery gate (no qualifying candidate / DR gate vetoed)" else
    if (isTRUE(out$clinical_admitted == 0L)) "clinical floor (no candidate with beta >= floor)" else "other"
  out
}
res <- parallel::mclapply(cases, function(cs) tryCatch(one(cs), error = function(e)
  data.frame(analysis = sprintf("%s_%d_%s", cs$st, cs$id, cs$lr), stage = paste("error:", conditionMessage(e)))),
  mc.cores = length(cases), mc.preschedule = FALSE)
cols <- unique(unlist(lapply(res, names)))
res <- do.call(rbind, lapply(res, function(s) { for (c in setdiff(cols, names(s))) s[[c]] <- NA; s[cols] }))
utils::write.csv(res, file.path(HERE, "results", "L2_no_identification.csv"), row.names = FALSE)
print(res, right = FALSE)
