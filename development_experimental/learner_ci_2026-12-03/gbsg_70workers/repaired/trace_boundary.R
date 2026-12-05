# Targeted pool-start check; no learner fitting and no observed-bank replay.
# Supply the installation and the adapter to exercise, plus a new text log.
args <- commandArgs(TRUE)
stopifnot(length(args) == 4L)
.libPaths(c(normalizePath(args[1L]), .libPaths()))
library(forestsearch)
source(normalizePath(args[2L]))
fixed <- readRDS(args[3L])
logfile <- args[4L]
stopifnot(!file.exists(logfile))
emit <- function(...) cat(..., "\n", file = logfile, append = TRUE, sep = "")

# do.call can place entire matrices, models and closures in a call object.
# Record call structure without expanding those arguments into text.
abbrev <- function(x, depth = 0L) {
  if (is.null(x)) return("NULL")
  if (is.name(x)) return(as.character(x))
  if (is.function(x)) return("<function>")
  if (is.call(x) && depth < 3L) {
    pieces <- as.list(x)
    nm <- names(pieces)
    head <- abbrev(pieces[[1L]], depth + 1L)
    ix <- seq_along(pieces)[-1L]
    parts <- vapply(head(ix, 32L), function(i) {
      tag <- if (length(nm) && nzchar(nm[i])) paste0(nm[i], "=") else ""
      paste0(tag, abbrev(pieces[[i]], depth + 1L))
    }, "")
    return(paste0(head, "(", paste(parts, collapse = ", "), ")"))
  }
  if (is.character(x) && length(x) == 1L) return(substr(x, 1L, 120L))
  dims <- dim(x)
  paste0("<", typeof(x), ":", if (length(dims)) paste(dims, collapse = "x") else length(x), ">")
}
capture <- function(e) {
  calls <- sys.calls()
  frames <- sys.frames()
  emit("ERROR: ", conditionMessage(e))
  emit("CONDITION CALL: ", abbrev(conditionCall(e)))
  for (i in seq_along(calls)) {
    if (identical(sys.function(i), tools::md5sum) &&
        exists("bytes", frames[[i]], inherits = FALSE)) {
      emit("md5sum raw input bytes: ", length(frames[[i]]$bytes))
    }
    if (identical(sys.function(i), getFromNamespace("uuid", "future"))) {
      obj <- frames[[i]]$source
      if (inherits(obj, "cluster"))
        emit("uuid source: ", paste(class(obj), collapse = "/"), ", nodes: ", length(obj),
             ", first-node attributes: ", paste(names(attributes(obj[[1L]])), collapse = ","))
    }
    emit(sprintf("%03d ", i), abbrev(calls[[i]]))
  }
}
pool <- list(plan = "multisession", workers = 70L, show_message = FALSE)
n <- length(fixed$subject_id)
# One parent per worker, two deterministic shared inner columns. These are
# execution probes only. The application generates fresh Gaussian draws.
control <- list(star = matrix(0, n, 70L), inner = cbind(rep(1,n), rep(-1,n)))
emit("Previous native forest fit used only to enter the original maxeffCons calibration adapter.")
emit("Installed package: ", find.package("forestsearch"))
emit("Package code SHA-256: ", digest::digest(file=file.path(find.package("forestsearch"),
     "R/forestsearch.rdb"), algo="sha256"))
emit("Probe: 70 multisession workers, 70 deterministic parents, 2 shared inner columns.")
warns <- character()
x <- tryCatch(withCallingHandlers(
  forest_mr_fixed_ci(fixed, calibration = control, parallel_args = pool),
  error = capture, warning = function(w) {
    msg <- paste(conditionMessage(w), "|", abbrev(conditionCall(w)))
    if (!msg %in% warns) emit("WARNING: ", msg)
    warns <<- c(warns, msg)
  }), error = identity)
emit("Warnings captured: ", length(warns))
if (inherits(x, "error")) {
  emit("Result: failed at captured boundary")
} else {
  dispatch <- attr(x$calibration$states, "parallel_dispatch")
  emit("Result: ", length(dispatch$worker_pid), " indexed parents returned from ",
       length(unique(dispatch$worker_pid)), " distinct workers.")
  stopifnot(identical(length(dispatch$worker_pid), 70L), all(dispatch$worker_pid != Sys.getpid()))
}
