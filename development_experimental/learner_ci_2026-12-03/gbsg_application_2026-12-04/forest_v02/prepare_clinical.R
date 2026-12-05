# Materialize the forest-only clinical cache once. Running again validates
# the archived capture, input order, fitted coordinates and original bytes.
path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
here <- dirname(normalizePath(path))
root <- normalizePath(file.path(here, "../../../.."))
stopifnot(identical(root, "/home/larryleon/Documents/GitHub/forestsearch"),
          identical(system2("git", c("-C", root, "rev-parse", "--show-toplevel"), stdout = TRUE), root),
          identical(system2("git", c("-C", root, "branch", "--show-current"), stdout = TRUE),
                    "experimental/mr-development"))
.libPaths(c(file.path(root, "dev/scratch/package_api_20261204/lib"), .libPaths()))
source(file.path(here, "forest_replay.R"))
file_sha <- function(f) digest::digest(file = f, algo = "sha256")
sha <- function(x) digest::digest(x, algo = "sha256", serializeVersion = 2L)
capfile <- file.path(here, "inputs/forest.rds")
path <- file.path(here, "inputs/clinical.rds")
manifest <- file.path(here, "results/clinical_manifest.csv")
cap <- readRDS(capfile)
stopifnot(identical(cap$fingerprints$package_code,
                    file_sha(file.path(find.package("forestsearch"), "R", "forestsearch.rdb"))))
atomic_save <- function(object, path, writer) {
  tmp <- tempfile(".prepare-", dirname(path))
  on.exit(unlink(tmp))
  writer(object, tmp)
  if (file.exists(path) || !file.rename(tmp, path)) stop("Cannot publish ", path)
}
if (file.exists(manifest)) {
  prior <- read.csv(manifest, stringsAsFactors = FALSE)
  stopifnot(nrow(prior) == 1L, identical(prior$native_rds_sha256, file_sha(capfile)),
            identical(prior$adapter_sha256, file_sha(file.path(here, "forest_replay.R"))),
            identical(prior$selector_sha256, file_sha(file.path(here, "forest_winners.cpp"))))
  if (file.exists(path)) stopifnot(identical(prior$clinical_rds_sha256, file_sha(path)))
}
if (file.exists(path)) {
  fixed <- readRDS(path)
} else {
  fixed <- forest_mr_prepare(cap)
  atomic_save(fixed, path, saveRDS)
}
cfit <- fixed$clinical
x <- cap$native_mr_inputs
g <- seq_along(x$asm$names)
stopifnot(identical(fixed$original_fit, cap$analysis),
          identical(fixed$input_sha256, cap$fingerprints),
          identical(fixed$subject_id, as.character(x$df$id)),
          identical(cfit$candidates, x$candidates[x$asm$keep]),
          identical(unname(cfit$Psi[, g, drop = FALSE]), unname(x$asm$B)),
          identical(cfit$beta_sub, x$asm$beta_hat),
          identical(cfit$se_sub, x$asm$sigma_D),
          identical(cfit$beta_comp[x$winset], x$bh_c[x$winset]),
          identical(cfit$se_comp[x$winset], x$sdv_c[x$winset]),
          identical(unname(cfit$Psi[, length(g) + x$winset, drop = FALSE]),
                    unname(x$Bc[, x$winset, drop = FALSE])))
row <- data.frame(subjects = length(fixed$subject_id), candidate_rows = length(g),
                  complement_rows_observed = length(x$winset),
                  complement_rows_additional = length(g) - length(x$winset),
                  finite_complement_coordinates = sum(is.finite(cfit$beta_comp)),
                  missing_complement_coordinates = sum(!is.finite(cfit$beta_comp)),
                  native_rds_sha256 = file_sha(capfile), clinical_rds_sha256 = file_sha(path),
                  ids_sha256 = sha(fixed$subject_id), ordered_family_sha256 = sha(cfit$candidates),
                  influences_sha256 = sha(cfit$Psi), clinical_sha256 = sha(cfit),
                  native_package_sha256 = cap$fingerprints$package_code,
                  adapter_sha256 = file_sha(file.path(here, "forest_replay.R")),
                  selector_sha256 = file_sha(file.path(here, "forest_winners.cpp")))
if (file.exists(manifest)) {
  stopifnot(identical(prior, row))
} else {
  atomic_save(row, manifest, function(x, path) write.csv(x, path, row.names = FALSE))
}
print(row[1:6], row.names = FALSE)
cat("Verified forest clinical cache SHA-256", file_sha(path), "\n")
