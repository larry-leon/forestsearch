# Deterministic arithmetic fixture. Neither the clinical columns nor the
# discovery columns below are estimates from a fitted clinical or learner model.
pkgload::load_all(".", quiet = TRUE)
dev <- "development_experimental"
study <- file.path(dev, "joint_replay_2026-12-03")
for (name in c("mr_exp_mr_calibration", "mr_exp_blocked_calibration",
               "mr_exp_forest_identifier", "mr_exp_dina_replay", "mr_exp_grf_replay")) {
  source(file.path(dev, "mr_exp", paste0(name, ".R")))
}

set.seed(120326)
n <- 24L
groups <- 3L
labels <- c("a", "b", "c")
ids <- sprintf("id%02d", seq_len(n))
# Share a deliberately nonzero clinical/discovery cross-covariance.
clinical_if <- matrix(rnorm(n * 2L * groups), n) / n
discovery_if <- 0.7 * clinical_if[, seq_len(groups)] + matrix(rnorm(n * groups), n) / n
dimnames(discovery_if) <- list(ids, labels)
dimnames(clinical_if) <- list(ids, c(labels, paste0(labels, "^c")))
clinical_if[, groups + 2L] <- NA_real_   # b's induced complement is unavailable
coef <- c(.20, .35, .45, -.10, NA_real_, -.30)
score <- setNames(c(.05, -.05, -.10), labels)
scale <- sqrt(colSums(clinical_if^2))
fit <- list(beta_sub = coef[1:3], beta_comp = coef[4:6],
            se_sub = scale[1:3], se_comp = scale[4:6], Psi = clinical_if,
            subject_id = ids, labels = labels)
discovery <- list(value = score, Psi = discovery_if)
bank <- function(m) matrix(rnorm(n * m), n, dimnames = list(ids, NULL))
observed_bank <- bank(96L)
outer_bank <- bank(80L)
inner_bank <- bank(60L)
stopifnot(any(abs(crossprod(clinical_if[, 1:3], discovery_if)) > .01))
size <- c(10L, 11L, 12L)

# Scalar specification independent of both learner callbacks. Use only on the
# fixture's effect-ranking configuration with all subgroup clinical fits present.
winner <- function(method, subgroup, discovery_score) {
  qualifiers <- which(discovery_score >= 0)
  if (!length(qualifiers)) return(NA_integer_)
  pool <- if (method == "DINA") qualifiers else seq_len(groups)
  pool <- pool[subgroup[pool] >= 0]
  if (!length(pool)) return(NA_integer_)
  pool[which.max(subgroup[pool])]
}

# Direct subject-wise projection for a single draw. Do not call the blocked
# perturbation or variance routines when constructing the scalar reference.
joint_if <- cbind(clinical_if, discovery_if)
project <- function(xi) vapply(seq_len(ncol(joint_if)), function(j) {
  sum(joint_if[, j] * xi)
}, numeric(1))
score_idx <- length(coef) + seq_len(groups)
base <- c(coef, score)
reference <- function(method, state, multipliers) {
  pick <- function(v) winner(method, v[1:3], v[score_idx])
  h <- pick(state)
  changes <- vapply(seq_len(ncol(multipliers)), function(b) project(multipliers[, b]),
                    numeric(length(state)))
  children <- apply(changes, 2L, function(d) pick(state + d))
  target <- function(offset) {
    id <- h + offset
    chosen <- changes[cbind(children + offset, seq_along(children))]
    fixed <- if (is.na(id)) rep(NA_real_, length(chosen)) else changes[id, ]
    ok <- which(is.finite(chosen) & is.finite(fixed))
    # The engine keeps all target fields missing if there is no parent winner.
    z <- c(count = if (is.na(h)) NA_integer_ else length(ok),
           selection = NA, fixed = NA, mr = NA, raw = NA, corrected = NA,
           se = NA, ij = NA, ordinary = NA)
    if (length(ok) < 2L) return(z)
    z["selection"] <- mean(chosen[ok])
    z["fixed"] <- mean(fixed[ok])
    bias <- unname(z["selection"] + z["fixed"])
    z["mr"] <- state[id] - bias
    residual <- bias - chosen[ok] - fixed[ok]
    weights <- multipliers[, ok, drop = FALSE]
    covariance <- rowMeans(sweep(weights, 1L, rowMeans(weights), "-") *
                             rep(residual, each = n))
    z["raw"] <- sum(covariance^2)
    z["corrected"] <- z["raw"] - n * mean(residual^2) / length(ok)
    z["se"] <- if (z["corrected"] > 0) sqrt(z["corrected"]) else
      if (z["raw"] > 0) sqrt(z["raw"]) else scale[id]
    z["ij"] <- (z["mr"] - base[id]) / z["se"]
    z["ordinary"] <- (z["mr"] - base[id]) / scale[id]
    z
  }
  list(h = h, children = children, sub = target(0L), comp = target(groups))
}

difference <- function(actual, expected, what) {
  actual <- as.numeric(actual)
  expected <- as.numeric(expected)
  if (length(actual) != length(expected) || !identical(is.na(actual), is.na(expected)) ||
      any(is.infinite(c(actual, expected)))) stop("Mismatch of available values for ", what)
  delta <- max(c(0, abs(actual - expected)), na.rm = TRUE)
  if (delta > 1e-10) stop("Discrepancy for ", what, ": ", delta)
  delta
}
quantiles <- function(x) {
  x <- sort(x[is.finite(x)])
  x[ceiling(length(x) * c(.95, .05, .975, .025))]
}

run_fixture <- function(method) {
  select <- if (method == "DINA") {
    mr_exp_dina_selector(size, discovery_floor = 0, effect_floor = 0)
  } else {
    mr_exp_grf_selector(data.frame(size = size), dmin.grf = 0, effect_floor = 0)
  }
  run <- function(discovery, outer = outer_bank) {
    mr_exp_forest_layers(fit, select, observed_bank, outer, inner_bank,
                         discovery = discovery, keep_winners = TRUE)
  }
  out <- run(discovery)
  obs <- reference(method, base, observed_bank)
  stopifnot(out$winner == obs$h)
  difference(attr(out$observed, "inner_winners"), obs$children, "observed bank selections")
  refs <- lapply(seq_len(ncol(outer_bank)), function(j) {
    reference(method, base + project(outer_bank[, j]), inner_bank)
  })
  parents <- vapply(refs, "[[", integer(1), "h")
  children <- vapply(refs, "[[", integer(ncol(inner_bank)), "children")
  difference(out$states$selected_index, parents, "outer selections")
  difference(attr(out$states, "inner_winners"), children, "nested selections")
  max_root <- max_endpoint <- max_state <- 0
  for (tar in c("sub", "comp")) {
    from_state <- function(field) vapply(refs, function(x) unname(x[[tar]][field]), numeric(1))
    label <- if (tar == "sub") "selected" else "complement"
    target_index <- parents + if (tar == "sub") 0L else groups
    fields <- c(count = paste0("n_inner_", tar), selection = paste0("bias_", tar, "_selection"),
                fixed = paste0("bias_", tar, "_fixed"), mr = paste0("mr_", tar),
                raw = paste0("ij_", tar, "_raw"), corrected = paste0("ij_", tar, "_corrected"),
                se = paste0("ij_", tar, "_se"))
    for (field in names(fields)) {
      col <- fields[[field]]
      max_state <- max(max_state, difference(out$states[[col]], from_state(field), col),
                       difference(out$observed[[col]], obs[[tar]][field], col))
    }
    for (variant in c("ij", "ordinary")) {
      roots <- from_state(variant)
      ordinary <- variant == "ordinary"
      actual <- if (ordinary) {
        (out$states[[fields["mr"]]] - coef[target_index]) / scale[target_index]
      } else out$states[[paste0("T_", tar)]]
      max_root <- max(max_root, difference(actual, roots, variant))
      q <- quantiles(roots)
      difference(out$critical[[variant]][[label]], q, "signed empirical quantiles")
      method_label <- if (ordinary) "Ordinary robust-SE MR" else "Nested MR calibrated IJ"
      interval <- out$intervals[out$intervals$target == label &
                                 out$intervals$method == method_label, ]
      columns <- c("lower_95", "upper_95", "lower_95_two_sided", "upper_95_two_sided")
      obs_id <- obs$h + if (tar == "sub") 0L else groups
      studentizer <- if (ordinary) scale[obs_id] else obs[[tar]]["se"]
      expected <- obs[[tar]]["mr"] - studentizer * q
      max_endpoint <- max(max_endpoint, difference(unlist(interval[columns]), expected, method_label))
    }
  }
  rejected <- which(score < 0)
  observed_reentry <- sum(obs$children %in% rejected)
  # Count reversals using discovery gate only, separate from the clinical floor.
  gate_open <- function(v) any(v[score_idx] >= 0)
  outer_states <- apply(outer_bank, 2L, function(xi) base + project(xi))
  child_increments <- apply(inner_bank, 2L, project)
  opens <- apply(outer_states, 2L, gate_open)
  child_gate <- apply(outer_states, 2L, function(parent) {
    apply(child_increments, 2L, function(child) gate_open(parent + child))
  })
  reopen <- sum(child_gate[, !opens, drop = FALSE])
  nonselection <- sum(is.na(parents))
  unequal <- sum(out$states$n_inner_comp < out$states$n_inner_sub, na.rm = TRUE)
  stopifnot(any(parents != obs$h, na.rm = TRUE), nonselection > 0, unequal > 0,
            any(!opens), reopen > 0, observed_reentry > 0,
            any(children[, !opens, drop = FALSE] %in% seq_len(groups)))
  if (method == "GRF") stopifnot(score[obs$h] < 0)
  # A missing score influence or a silent reordering must fail before replay.
  broken <- discovery
  broken$Psi <- NULL
  misaligned <- discovery
  misaligned$Psi <- discovery$Psi[rev(seq_len(n)), , drop = FALSE]
  reordered_bank <- outer_bank[rev(seq_len(n)), , drop = FALSE]
  for (expr in list(quote(run(broken)), quote(run(misaligned)), quote(run(discovery, reordered_bank)))) {
    stopifnot(inherits(try(eval(expr), silent = TRUE), "try-error"))
  }
  data.frame(engine_fixture = method, observed_winner = labels[obs$h], observed_draws = ncol(observed_bank),
             outer_draws = length(parents), child_draws_per_parent = nrow(children),
             outer_no_winner = nonselection, outer_winner_changes = sum(parents != obs$h, na.rm = TRUE),
             outer_gate_closed = sum(!opens), children_gate_reopened = reopen,
             obs_draws_selecting_initial_discovery_failures = observed_reentry,
             parents_with_fewer_complement_draws = unequal, max_state_error = max_state,
             max_root_error = max_root, max_endpoint_error = max_endpoint)
}
results <- do.call(rbind, lapply(c("DINA", "GRF"), run_fixture))
write.csv(results, file.path(study, "results", "joint_engine.csv"), row.names = FALSE)
print(results, row.names = FALSE)
