# Verify the incremental maxeffCons integration using the original captured GBSG
# fit, a 64-draw prefix of its native observed bank, and two short new banks.
# Rscript --vanilla <study>/forest_v02/verify_forest.R
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, "../../../.."))
.libPaths(c(file.path(root, "dev/scratch/package_api_20261204/lib"), .libPaths()))
library(forestsearch)
source(file.path(here, "forest_replay.R"), local = TRUE)
engine <- environment(forestsearch::mr_exp_forestsearch_ci)
input <- file.path(here, "inputs", "forest.rds")
key <- digest::digest(file = input, algo = "sha256")
capture <- readRDS(input)
a <- capture$native_mr_inputs
original <- capture$analysis
asm <- a$asm
g <- seq_along(asm$names)
n <- nrow(a$df)
h <- a$sel
family <- a$candidates[asm$keep]
base_sub <- asm$beta_hat
threshold <- pmax(a$admission$effect_floor, a$admission$consistency$c_cons +
    qnorm((1 + 0.895) / 2) * asm$sigma_D)
stopifnot(identical(threshold, a$t_g), identical(names(family), asm$names))
# Independent scalar oracle: native MR's first maximum among admitted indices.
pick <- function(x) {
  pass <- which(x[g] >= threshold)
  if (length(pass)) pass[which.max(x[pass])] else NA_integer_
}
checks <- list()
record <- function(check, count, error = 0) {
  checks[[length(checks) + 1L]] <<- data.frame(check, count, maximum_absolute_error = error)
}
compare <- function(x, y) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  stopifnot(length(x) == length(y), identical(is.finite(x), is.finite(y)))
  e <- max(c(0, abs(x[is.finite(x)] - y[is.finite(y)])))
  stopifnot(e < 2e-10)
  e
}
native <- original$mr_inference
stopifnot(identical(original$sg_focus, "maxeffCons") ||
          identical(original$args_call_all$sg_focus, "maxeffCons"))
df <- original$args_call_all$df.analysis
selection <- which(df$er <= 0 & df$size <= 35)
stopifnot(identical(selection, as.integer(family[[h]])), identical(pick(base_sub), h),
          identical(selection, which(original$grp.consistency$sg.harm.id == 1)),
          identical(as.character(df$id), as.character(a$df$id)),
          identical(as.integer(a$df$Event), as.integer(df$status)),
          identical(as.integer(a$df$Treat), as.integer(df$hormon)),
          all(df$time_months == a$df$Y), length(selection) == native$n_selected)
record("native clinical coding, observed identity and unperturbed MR membership", n)
# Preserve native order and identical memberships. Quantify the actual draw
# discrepancy with an event-filtered family without using that family in MR.
arm_pass <- vapply(family, function(ix)
  all(vapply(0:1, function(k) sum(a$df$Event[ix][a$df$Treat[ix] == k]) >= 10, logical(1))),
  logical(1))
native_winners <- native$reselection$winner
record("native retained family rows", length(family))
record("native MR rows below at least one observed per-arm event minimum", sum(!arm_pass))
record("original-bank winners below an observed per-arm event minimum", sum(!arm_pass[native_winners], na.rm = TRUE))
record("original-bank winners below the zero-state MR screen", sum(base_sub[native_winners] < threshold[native_winners], na.rm = TRUE))
record("original-bank no-selection draws", sum(is.na(native_winners)))
record("zero-state MR passers", sum(base_sub >= threshold))
stopifnot(all(arm_pass[base_sub >= threshold]), any(!arm_pass[na.omit(native_winners)]))
fixed <- readRDS(file.path(here, "inputs", "clinical.rds"))
cf <- fixed$clinical
stopifnot(identical(cf$candidates, family), identical(cf$subject_id, as.character(a$df$id)),
          identical(cf$complement_members, lapply(family, function(ix) setdiff(seq_len(n), ix))),
          identical(cf$beta_sub, asm$beta_hat), identical(cf$se_sub, asm$sigma_D))
record("ordered clinical coefficients, influence columns and complements", length(g),
       compare(cf$Psi[, g], asm$B))
selector <- forest_mr_selector(cf, a$admission, a$digits)
stopifnot(identical(as.integer(selector(matrix(base_sub, ncol = 1L))), h))
# Equality at the rounded admission threshold, a score just below it, a
# reassigned winner, and exact ties verify native first-index ordering.
edge <- matrix(threshold - 1, length(g), 5L)
edge[h, 1] <- threshold[h]
edge[h, 2] <- threshold[h] - 1e-9
edge[1:2, 3] <- max(threshold[1:2]) + 1
edge[2, 4] <- threshold[2] + 1
stopifnot(identical(as.integer(selector(edge)), c(h, NA_integer_, 1L, 2L, NA_integer_)))
record("inclusive consistency floor, tie order, changed winner and no selection", ncol(edge))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(a$seed)
bank <- function(b) matrix(rnorm(n * b), n, b, dimnames = list(cf$subject_id, NULL))
obs <- bank(64)
set.seed(32611L)
star <- bank(24)
inner <- bank(48)
rng <- .Random.seed
q <- forest_mr_chain(fixed, obs, star, inner, keep_winners = TRUE)
stopifnot(identical(rng, .Random.seed))
cal <- q$calibration
base <- c(cf$beta_sub, cf$beta_comp)
scales <- c(cf$se_sub, cf$se_comp)
project <- function(b) crossprod(cf$Psi, b)
delta <- project(obs)
obs_ids <- as.integer(apply(base + delta, 2, pick))
stopifnot(identical(obs_ids, native_winners[seq_len(ncol(obs))]),
          identical(obs_ids, as.integer(q$analysis$mr_inference$reselection$winner)))
record("native saved-bank prefix and refreshed observed identities", length(obs_ids))
states <- base + project(star)
inc <- project(inner)
parents <- as.integer(apply(states, 2, pick))
children <- vapply(seq_len(ncol(star)), function(j)
  as.integer(apply(states[, j] + inc, 2, pick)), integer(ncol(inner)))
stopifnot(identical(parents, as.integer(cal$states$selected_index)),
          identical(unname(children), unname(attr(cal$states, "inner_winners"))))
record("all parent identities on the supplied Gaussian bank", length(parents))
record("all child identities on the common supplied inner bank", length(children))
# Scalar target calculation on child-specific usable draws, independent of
# the installed blocked implementation. The outer root uses the original
# coefficient at the parent's identity, including that identity's complement.
get_target <- function(parent, inc, bank, win, parent_id, offset) {
  empty <- c(count = NA_real_, mr = NA_real_, selected = NA_real_, fixed = NA_real_,
             scale = NA_real_, ij = NA_real_, ordinary = NA_real_)
  if (is.na(parent_id)) return(empty)
  ix <- parent_id + offset
  selected <- inc[cbind(win + offset, seq_along(win))]
  fixed <- inc[ix, ]
  good <- which(is.finite(selected) & is.finite(fixed))
  k <- length(good)
  empty["count"] <- k
  if (k < 2 || !is.finite(parent[ix])) return(empty)
  t1 <- mean(selected[good]); t2 <- mean(fixed[good])
  mr <- parent[ix] - t1 - t2
  residual <- (t1 + t2) - selected[good] - fixed[good]
  weights <- bank[, good, drop = FALSE]
  cov <- drop((weights - rowMeans(weights)) %*% residual) / k
  raw <- sum(cov^2)
  corrected <- raw - nrow(weights) * mean(residual^2) / k
  scale <- if (corrected > 0) sqrt(corrected) else if (raw > 0) sqrt(raw) else scales[ix]
  unname_values <- c(k, mr, t1, t2, scale, (mr - base[ix]) / scale, (mr - base[ix]) / scales[ix])
  setNames(unname_values, names(empty))
}
for (target in c("selected", "complement")) {
  comp <- target == "complement"
  suffix <- if (comp) "comp" else "sub"
  offset <- if (comp) length(g) else 0L
  observed <- get_target(base, delta, obs, obs_ids, h, offset)
  native_obs <- q$analysis$mr_inference
  if (comp) native_obs <- native_obs$complement
  err <- compare(observed[c("count", "mr", "selected", "fixed", "scale")],
                 c(native_obs$debiased$ij_draws, log(native_obs$debiased$est),
                   native_obs$selection_bias, native_obs$fixed_bias, native_obs$debiased$se_ij_two_term))
  record(paste(target, "supplied-bank native MR, both corrections and original IJ"), ncol(obs), err)
  roots <- vapply(seq_len(ncol(star)), function(j)
    get_target(states[, j], inc, inner, children[, j], parents[j], offset), observed)
  err <- max(compare(roots["count", ], cal$states[[paste0("n_inner_", suffix)]]),
             compare(roots["mr", ], cal$states[[paste0("mr_", suffix)]]),
             compare(roots["ij", ], cal$states[[paste0("T_", suffix)]]))
  record(paste(target, "scalar versus blocked inner counts, MR and IJ roots"), ncol(star), err)
  for (method in c("ij", "ordinary")) {
    r <- q$intervals[q$intervals$target == target & q$intervals$method == paste0("calibrated_", method), ]
    qr <- quantile(roots[method, ], c(.95, .05, .975, .025), type = 1L, names = FALSE, na.rm = TRUE)
    s <- if (method == "ij") observed["scale"] else scales[h + offset]
    ref <- as.numeric(observed["mr"] - s * qr)
    stopifnot(nrow(r) == 1L, isTRUE(r$available), r$usable_roots == sum(is.finite(roots[method, ])))
    fields <- c("lower_95", "upper_95", "lower_95_two_sided", "upper_95_two_sided")
    record(paste(target, method, "scalar signed type-1 endpoints"), length(fields),
           compare(ref, unlist(r[fields])))
  }
}
stopifnot(identical(digest::digest(file = input, algo = "sha256"), key),
          identical(capture, readRDS(input)), identical(rng, .Random.seed))
record("immutable fitted input and unchanged caller RNG state", 1L)
records <- do.call(rbind, checks)
out <- file.path(here, "results", "forest_checks.csv")
tmp <- tempfile(tmpdir = dirname(out))
write.csv(records, tmp, row.names = FALSE)
if (file.exists(out)) {
  stopifnot(identical(readLines(out), readLines(tmp)))
  unlink(tmp)
} else stopifnot(file.rename(tmp, out))
print(records, row.names = FALSE)

# Adapt the deterministic zero-/one-count fixture of the December 4
# check_availability.R to the actual selector. A copied target column is made
# unavailable to model a failed complement fit; the real GBSG input is intact.
# The constructed banks below exercise arithmetic and do not measure precision.
j <- which(!is.na(obs_ids) & obs_ids != h)[1L]
bad <- obs_ids[j]
twin <- vapply(family, setequal, logical(1), family[[bad]])
test <- fixed
test$clinical$beta_comp[twin] <- NA_real_
test$clinical$se_comp[twin] <- NA_real_
test$clinical$Psi[, length(g) + which(twin)] <- NA_real_
x <- obs[, rep(j, 24L), drop = FALSE]
edge_records <- list()
for (count in 0:1) {
  if (count == 1L) x[, 1L] <- 0
  z <- forest_mr_chain(test, x, star, inner)
  sub <- subset(z$intervals, target == "selected" & source == "calibration")
  cp <- subset(z$intervals, target == "complement" & source == "calibration")
  cp_native <- subset(z$intervals, target == "complement" & source == "native")
  stopifnot(nrow(cp) == 2, nrow(sub) == 2, nrow(cp_native) == 2,
            all(cp_native$available), all(sub$available), all(cp$usable_roots > 0),
            all(sub$observed_usable == ncol(x)), all(cp$observed_usable == count),
            all(cp$available == (count == 1L)), all(cp$observed_ij_source == "wald_fallback"))
  if (!count) stopifnot(all(grepl("zero usable", cp$reason, fixed = TRUE)))
  if (count) stopifnot(all(is.na(cp$reason)))
  edge_records[[count + 1L]] <- data.frame(observed_complement_usable = count,
      observed_subgroup_usable = sub$observed_usable, method = cp$method,
      complement_usable_roots = cp$usable_roots, complement_available = cp$available,
      subgroup_available = sub$available, complement_ij_source = cp$observed_ij_source,
      reason = cp$reason)
}
absent <- capture
absent$native_mr_inputs$selected_members <- integer()
stopifnot(grepl("selected no subgroup", as.character(try(forest_mr_prepare(absent), silent = TRUE)), fixed = TRUE))
stopifnot(identical(digest::digest(file = input, algo = "sha256"), key),
          identical(fixed$clinical$beta_comp, cf$beta_comp), identical(.Random.seed, rng))
edge_records <- do.call(rbind, edge_records)
out <- file.path(here, "results", "forest_boundary_checks.csv")
tmp <- tempfile(tmpdir = dirname(out))
write.csv(edge_records, tmp, row.names = FALSE, na = "")
if (file.exists(out)) {
  stopifnot(identical(readLines(out), readLines(tmp)))
  unlink(tmp)
} else stopifnot(file.rename(tmp, out))
print(edge_records, row.names = FALSE)
