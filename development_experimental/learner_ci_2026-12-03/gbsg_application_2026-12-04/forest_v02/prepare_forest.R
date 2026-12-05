# Run from any directory using Rscript --vanilla. The frozen input and package
# identities are verified before an existing forest object can be reused.
args <- commandArgs(FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE))))
study <- dirname(here)
root <- normalizePath(file.path(study, "../../.."))
stopifnot(identical(normalizePath(system2("git", c("-C", root, "rev-parse", "--show-toplevel"), stdout = TRUE)), root),
          identical(system2("git", c("-C", root, "branch", "--show-current"), stdout = TRUE),
                    "experimental/mr-development"))
.libPaths(c(file.path(root, "dev/scratch/package_api_20261204/lib"), .libPaths()))
sha <- function(x) digest::digest(x, algo = "sha256", serializeVersion = 2L)
file_sha <- function(x) digest::digest(file = x, algo = "sha256")
source_fit <- file.path(study, "inputs", "DINA.rds")
v01 <- read.csv(file.path(study, "results", "DINA_fit_manifest.csv"), stringsAsFactors = FALSE)
stopifnot(identical(file_sha(source_fit), v01$wrapper_file_sha256))
df <- readRDS(source_fit)$analysis$args_call_all$df.analysis
stopifnot(identical(sha(df), v01$data_sha256))
# vignettes/articles/gbsg-table1.qmd, fit-fs, with the requested maxeffCons
# focus and the same Gaussian two-term MR/IJ as the other two GBSG analyses.
settings <- list(df.analysis = df, outcome.name = "time_months", event.name = "status",
                 treat.name = "hormon", id.name = "id",
                 confounders.name = c("age", "meno", "size", "grade3", "nodes", "pgr", "er"),
                 is.RCT = TRUE, est.scale = "hr", seedit = 8316951L,
                 conf.cont_jcuts = list(er = 10, pgr = 10), conf_force = c("er <= 0", "pgr <= 0"),
                 n.min = 60, d0.min = 10, d1.min = 10, maxk = 2,
                 subgroup_method = "consistency", sg_focus = "maxeffCons",
                 hr.threshold = 1, hr.consistency = 1, consistency_method = "resample",
                 pconsistency.threshold = 0.90, pconsistency.digits = 2, stop_threshold = NULL,
                 mr_inference = TRUE,
                 mr_inference_args = list(ci_method = "ij", ij_residual = "two_term",
                                          multiplier = "gaussian", draws = 5000L,
                                          seed = 8316951L, include_complement = TRUE),
                 quiet = TRUE, parallel_args = list(plan = "sequential"))
ns <- asNamespace("forestsearch")
fingerprints <- list(data = sha(df), v01_source = file_sha(source_fit), settings = sha(settings),
                     package_code = file_sha(file.path(find.package("forestsearch"), "R", "forestsearch.rdb")),
                     article = file_sha(file.path(root, "vignettes/articles/gbsg-table1.qmd")))
stopifnot(identical(fingerprints$package_code, v01$package_code_sha256),
          identical(fingerprints$article, v01$article_sha256))
fit_once <- function() {
  # A read-only exit observer copies the exact MR frame the installed native
  # search used. The process delegates the selection and inference to the
  # original function, including candidate insertion, fitting and tie order.
  # No multiplier matrix is archived. Native complement fits exist only for
  # the observed identity and candidates that won a native observed draw.
  fields <- c("df", "candidates", "spec", "admission", "selected_members", "asm", "sel",
              "t_g", "reselection", "selection_rule", "pconsistency.digits", "digits",
              "ij_residual", "multiplier", "draws", "seed", "include_complement",
              "winset", "Bc", "bh_c", "sdv_c")
  captured <- NULL
  observer <- function(frame) {
    if (!is.null(captured)) stop("More than one forest MR call")
    retained <- intersect(fields, ls(frame, all.names = TRUE))
    captured <<- mget(retained, envir = frame, inherits = FALSE)
    invisible(NULL)
  }
  opt <- options(forestsearch.gbsg_v02_observer = observer)
  on.exit(options(opt), add = TRUE)
  trace("fs_mr_inference", where = ns, print = FALSE,
        exit = quote(getOption("forestsearch.gbsg_v02_observer")(environment())))
  on.exit(untrace("fs_mr_inference", where = ns), add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(settings$seedit)
  start <- proc.time()
  native <- do.call(forestsearch::forestsearch, settings)
  duration <- proc.time() - start
  if (!is.null(native$sg.harm)) {
    stopifnot(!is.null(native$mr_inference), !is.null(captured),
              identical(native$mr_inference$n_family, length(captured$asm$names)),
              identical(native$mr_inference$selected_index, captured$sel))
  }
  list(analysis = native, native_mr_inputs = captured, fingerprints = fingerprints,
       native_seconds = unname(duration["elapsed"]), cpu_seconds = unname(sum(duration[c(1,2)])),
       package_version = as.character(utils::packageVersion("forestsearch")),
       survival_version = as.character(utils::packageVersion("survival")))
}
out <- file.path(here, "inputs", "forest.rds")
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
if (file.exists(out)) {
  manifest <- file.path(here, "results", "native_manifest.csv")
  if (file.exists(manifest))
    stopifnot(identical(file_sha(out), read.csv(manifest, stringsAsFactors = FALSE)$fit_sha256))
  saved <- readRDS(out)
  stopifnot(identical(fingerprints, saved$fingerprints))
} else {
  saved <- fit_once()
  tmp <- tempfile(".forest-", tmpdir = dirname(out))
  saveRDS(saved, tmp)
  if (file.exists(out) || !file.rename(tmp, out)) stop("Unable to save forest fit, temp retained at ", tmp)
}
cat("Frozen forest fit:", out, "\nSHA256:", file_sha(out), "\n")
print(saved$analysis$sg.harm)
