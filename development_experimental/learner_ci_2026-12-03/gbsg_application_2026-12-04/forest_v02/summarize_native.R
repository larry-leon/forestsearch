# Summarize the saved native forest run. No search, fit or multiplier is run.
args <- commandArgs(FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE))))
fit_file <- file.path(here, "inputs", "forest.rds")
saved <- readRDS(fit_file)
native <- saved$analysis
mrs <- saved$native_mr_inputs
out <- file.path(here, "results")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
sha <- function(x) digest::digest(x, algo = "sha256", serializeVersion = 2L)
file_sha <- function(x) digest::digest(file = x, algo = "sha256")
publish <- function(x, name) {
  tmp <- tempfile(".native-", tmpdir = out)
  on.exit(unlink(tmp))
  write.csv(x, tmp, row.names = FALSE, na = "")
  dest <- file.path(out, name)
  if (file.exists(dest)) {
    if (!identical(file_sha(tmp), file_sha(dest))) stop("Saved table differs: ", dest)
  } else if (!file.rename(tmp, dest)) stop("Could not publish ", dest)
}
data <- native$args_call_all$df.analysis
selected <- which(native$grp.consistency$sg.harm.id == 1L)
other <- setdiff(seq_len(nrow(data)), selected)
groups <- list(selected = selected, complement = other)
counts <- do.call(rbind, lapply(names(groups), function(target) {
  rows <- groups[[target]]
  do.call(rbind, lapply(0:1, function(a) {
    sub <- rows[data$hormon[rows] == a]
    data.frame(learner = "Forest search", target, hormon = a, subjects = length(sub),
               events = sum(data$status[sub]))
  }))
}))
publish(counts, "native_arm_counts.csv")
funnel <- unlist(native$find.grps$filter_counts[vapply(native$find.grps$filter_counts,
                                                      is.numeric, logical(1))])
funnel <- c(funnel, n_passed_consistency = native$grp.consistency$n_passed)
mr <- native$mr_inference
log_ledger <- function(target, method, z, field, se, usable, source) {
  ok <- !is.null(z) && all(is.finite(unlist(z[c("est","lower","upper")]))) &&
    all(unlist(z[c("est","lower","upper")]) > 0)
  value <- function(key) if (ok) as.numeric(z[[key]]) else NA_real_
  data.frame(target, method, measurement = "HR", native_field = field,
             log_estimate = log(value("est")), log_lower = log(value("lower")), log_upper = log(value("upper")),
             hr_estimate = value("est"), hr_lower = value("lower"), hr_upper = value("upper"),
             log_se = if (is.null(se)) NA_real_ else se,
             available = ok, reason = if (ok) "" else "Native interval unavailable for this target.",
             observed_usable = if (is.null(usable)) NA_integer_ else usable,
             observed_ij_source = if (is.null(source)) NA_character_ else source)
}
intervals <- do.call(rbind, lapply(names(groups), function(target) {
  z <- if (target == "selected") mr else mr$complement
  rbind(log_ledger(target, "Unadjusted", z$naive, "naive", z$debiased$se_wald,
                   z$debiased$ij_draws, z$debiased$ij_source),
        log_ledger(target, "MR-IJ normal", z$debiased, "debiased", z$debiased$se_ij,
                   z$debiased$ij_draws, z$debiased$ij_source))
}))
publish(intervals, "native_intervals.csv")
manifest <- data.frame(method = "consistency", sg_focus = "maxeffCons",
                       selected_rule = paste(native$sg.harm, collapse = " & "),
                       n = nrow(data), n_selected = length(selected), n_complement = length(other),
                       hr_threshold = native$threshold_config$screening_natural,
                       hr_consistency = native$threshold_config$consistency_natural,
                       p_star = native$threshold_config$pconsistency,
                       pconsistency_digits = native$args_call_all$pconsistency.digits,
                       consistency_method = native$args_call_all$consistency_method,
                       stop_threshold_is_null = is.null(native$grp.consistency$stop_threshold),
                       observed_seed = native$args_call_all$seedit, native_draws = native$args_call_all$mr_inference_args$draws,
                       package_version = saved$package_version, survival_version = saved$survival_version,
                       package_rdb_sha256 = saved$fingerprints$package_code,
                       article_sha256 = saved$fingerprints$article,
                       settings_sha256 = saved$fingerprints$settings,
                       data_sha256 = saved$fingerprints$data, id_sha256 = sha(as.character(data$id)),
                       source_v01_sha256 = saved$fingerprints$v01_source, fit_sha256 = file_sha(fit_file),
                       native_seconds = saved$native_seconds, native_cpu_seconds = saved$cpu_seconds)
if (!is.null(mrs) && length(selected)) {
  g <- mrs$asm
  fam <- mrs$candidates[g$keep]
  stopifnot(identical(mrs$df$id, data$id), identical(mrs$selected_members, selected),
            identical(as.integer(fam[[mrs$sel]]), selected), identical(names(fam), g$names))
  events <- lapply(0:1, function(a) vapply(fam, function(ix) {
    sum(data$status[ix] * (data$hormon[ix] == a))
  }, numeric(1)))
  passing <- g$beta_hat >= mrs$t_g
  zero <- if (any(passing)) which(passing)[which.max(g$beta_hat[passing])] else NA_integer_
  event_ok <- events[[1]] >= native$args_call_all$d0.min & events[[2]] >= native$args_call_all$d1.min
  size_ok <- lengths(fam) > native$args_call_all$n.min
  winners <- native$mr_inference$reselection$winner
  winner_frequency <- tabulate(winners, nbins = length(fam))
  ledger <- data.frame(native_row = seq_along(fam), native_label = g$names, subjects = lengths(fam),
                       untreated_events = events[[1]], treated_events = events[[2]], original_event_minima = event_ok,
                       original_size_rule = size_ok, log_hr = g$beta_hat, log_ordinary_se = g$sigma_D,
                       log_mr_admission_floor = mrs$t_g, passes_mr_at_zero = passing,
                       observed_native_winner = seq_along(fam) == mrs$sel,
                       zero_mr_winner = seq_along(fam) == zero,
                       native_observed_draw_wins = winner_frequency, membership_sha256 = vapply(fam, function(ix) sha(as.integer(ix)), ""))
  publish(ledger, "native_candidate_ledger.csv")
  publish(as.data.frame(native$grp.consistency$out_sg$result), "native_qualifiers.csv")
  funnel <- c(funnel, mr_supplied = length(mrs$candidates), mr_estimable = length(fam),
              mr_distinct_memberships = length(unique(ledger$membership_sha256)),
              mr_rows_at_size_boundary = sum(!size_ok), mr_rows_below_event_minimum = sum(!event_ok),
              mr_rows_failing_size_or_events = sum(!size_ok | !event_ok),
              mr_zero_passers = sum(passing), mr_distinct_zero_passers = length(unique(ledger$membership_sha256[passing])),
              observed_selected_row = mrs$sel, mr_zero_winner_row = zero,
              observed_reselection_usable = sum(!is.na(winners)), observed_reselection_no_winner = sum(is.na(winners)),
              observed_wins_below_event_minimum = sum(winner_frequency[!event_ok]),
              observed_wins_at_size_boundary = sum(winner_frequency[!size_ok]),
              observed_wins_failing_size_or_events = sum(winner_frequency[!event_ok | !size_ok]))
  manifest$mr_family_sha256 <- sha(fam)
  manifest$mr_subgroup_influence_sha256 <- sha(g$B)
  manifest$mr_complement_cached_rows <- sum(is.finite(mrs$bh_c))
  manifest$mr_native_selector <- mrs$reselection
  manifest$native_winner <- mr$selected_label
  manifest$zero_winner <- g$names[zero]
}
publish(data.frame(stage = names(funnel), count = unname(funnel)), "native_funnel.csv")
publish(manifest, "native_manifest.csv")
print(counts, row.names = FALSE)
print(intervals[c("target","method","hr_estimate","hr_lower","hr_upper","available")], row.names = FALSE)
