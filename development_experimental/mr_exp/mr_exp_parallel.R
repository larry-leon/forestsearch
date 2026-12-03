# Experimental dataset-level execution adapter.
# This file does not implement or alter any statistical estimator.

mr_exp_make_rng_streams <- function(n, seed) {
  if (length(n) != 1L || is.na(n) || n < 1L || n != as.integer(n))
    stop("`n` must be a positive integer", call. = FALSE)
  if (length(seed) != 1L || !is.numeric(seed) || !is.finite(seed) ||
      seed != as.integer(seed))
    stop("`seed` must be one finite integer", call. = FALSE)

  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)

  RNGkind("L'Ecuyer-CMRG")
  set.seed(as.integer(seed))
  streams <- vector("list", as.integer(n))
  streams[[1L]] <- get(".Random.seed", envir = .GlobalEnv)
  if (n > 1L) {
    for (i in 2:as.integer(n))
      streams[[i]] <- parallel::nextRNGStream(streams[[i - 1L]])
  }
  streams
}

mr_exp_map_datasets <- function(tasks, worker, workers = 1L,
                                seed_streams = NULL, seed = 1L,
                                dataset_ids = NULL, ...) {
  if (!is.list(tasks) || is.data.frame(tasks) || !length(tasks))
    stop("`tasks` must be a non-empty list of dataset/task objects", call. = FALSE)
  if (!is.function(worker)) stop("`worker` must be a function", call. = FALSE)
  if (length(workers) != 1L || !is.numeric(workers) || !is.finite(workers) ||
      workers < 1 || workers != as.integer(workers))
    stop("`workers` must be one positive integer", call. = FALSE)
  workers <- as.integer(workers)
  n_tasks <- length(tasks)

  if (is.null(dataset_ids)) {
    task_names <- names(tasks)
    if (!is.null(task_names) && length(task_names) == n_tasks &&
        all(!is.na(task_names) & nzchar(task_names))) {
      dataset_ids <- task_names
    } else {
      dataset_ids <- seq_len(n_tasks)
    }
  }
  if (length(dataset_ids) != n_tasks || anyNA(dataset_ids) ||
      anyDuplicated(as.character(dataset_ids)))
    stop("`dataset_ids` must be unique, non-missing, and match `tasks`", call. = FALSE)

  if (is.null(seed_streams)) {
    seed_streams <- mr_exp_make_rng_streams(n_tasks, seed)
  } else {
    if (!is.list(seed_streams) || length(seed_streams) != n_tasks ||
        any(!vapply(seed_streams, function(x) is.integer(x) && length(x) == 7L &&
                    identical(x[[1L]], 10407L), logical(1))))
      stop("`seed_streams` must be one L'Ecuyer-CMRG .Random.seed state per task",
           call. = FALSE)
    stream_keys <- vapply(seed_streams, paste, collapse = ",", character(1))
    if (anyDuplicated(stream_keys))
      stop("`seed_streams` must be distinct across tasks", call. = FALSE)
  }

  run_one <- function(i) {
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
    old_kind <- RNGkind()
    on.exit({
      do.call(RNGkind, as.list(old_kind))
      if (had_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)

    RNGkind("L'Ecuyer-CMRG")
    assign(".Random.seed", seed_streams[[i]], envir = .GlobalEnv)
    started <- proc.time()[["elapsed"]]
    tryCatch({
      value <- worker(tasks[[i]], ...)
      list(dataset_id = dataset_ids[[i]], status = "ok", result = value,
           error = "", elapsed_seconds = proc.time()[["elapsed"]] - started,
           pid = Sys.getpid())
    }, error = function(e) {
      list(dataset_id = dataset_ids[[i]], status = "error", result = NULL,
           error = conditionMessage(e),
           elapsed_seconds = proc.time()[["elapsed"]] - started,
           pid = Sys.getpid())
    })
  }

  indices <- seq_len(n_tasks)
  if (workers == 1L) {
    outputs <- lapply(indices, run_one)
  } else {
    if (.Platform$OS.type != "unix")
      stop("parallel mode uses `parallel::mclapply()` and requires a Unix-like OS",
           call. = FALSE)
    outputs <- parallel::mclapply(
      indices, run_one, mc.cores = workers,
      mc.preschedule = TRUE, mc.set.seed = FALSE)
  }

  # A fork that exits before returning is recorded as a failed task while
  # retaining the original task order and identifier.
  for (i in indices) {
    if (inherits(outputs[[i]], "try-error") || is.null(outputs[[i]]) ||
        !is.list(outputs[[i]])) {
      msg <- if (inherits(outputs[[i]], "try-error"))
        as.character(outputs[[i]])[[1L]] else "parallel worker returned no result"
      outputs[[i]] <- list(dataset_id = dataset_ids[[i]], status = "error",
                           result = NULL, error = msg,
                           elapsed_seconds = NA_real_, pid = NA_integer_)
    }
  }
  names(outputs) <- as.character(dataset_ids)
  outputs
}
