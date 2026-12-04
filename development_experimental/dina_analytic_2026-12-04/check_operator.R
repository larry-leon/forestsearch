# Fixtures are the first original Table 1 trial at each gap. Independent native
# fits check the coefficient map, clinical ranking and full covariance blocks.
dina_analytic_check <- function(inputs, directory) {
  base <- "development_experimental/learner_table1_2026-12-03"
  source(file.path(base, "trial.R"), local = TRUE)
  records <- readRDS(file.path(base, "results", "production_records.rds"))
  records <- records[records$replicate_id == 1L & records$learner == "DINA" &
                       records$target == "selected" & records$method == "Unadjusted", ]
  mask <- inputs$mask
  family <- inputs$family
  strata <- dina_analytic_strata
  all_masks <- rbind(mask, 1L - mask)
  membership <- function(m, x) which(as.logical(m[match(paste0(x$X1,x$X2), strata$stratum)]))
  labels <- function(x) {
    cut <- function(v,d,q) paste(v, ifelse(d == "left","<=",">="),q)
    one <- cut(x$v1,x$d1,x$c1)
    two <- !is.na(x$v2)
    one[two] <- paste(one[two], cut(x$v2[two],x$d2[two],x$c2[two]), sep = " & ")
    one
  }
  checks <- lapply(inputs$fixtures, function(z) {
    d <- z$d
    k <- z$k
    args <- learner_table1_args(d, "DINA", z$seeds)
    args$calibration <- args$mr_inference_args <- NULL
    args$mr_inference <- FALSE
    a <- do.call(forestsearch, args)
    tab <- a$grp.consistency$out_sg$candidates
    native <- a$dina_res
    phi <- drop(crossprod(z$weights, d$Y))
    b <- phi[1:3]
    # Native full baseline family for this fixture also checks rank order and
    # duplicate rules that the observed discovery threshold may have removed.
    unfiltered <- dina_subgroup(native, d, covariates = c("X1","X2"), n_min = 60L,
      max_depth = 2L, m_diff = -1e20, sg_focus = "maxeff", tau_sign = 1)
    stopifnot(identical(labels(unfiltered$candidates), family$label))
    tau <- as.vector(inputs$frac %*% cbind(1, as.matrix(strata[c("X1","X2")])) %*% b)
    md <- as.vector(inputs$frac %*% phi[4:7])
    permitted <- tau >= 0
    stopifnot(identical(family$label[permitted], labels(tab)), all(tab$tau_hat >= 0))
    admitted <- which(permitted & md >= 0)
    i <- if (length(admitted)) admitted[which.max(md[admitted])] else NA_integer_
    sel <- if (is.na(i)) integer() else membership(mask[i,],d)
    stopifnot(identical(sel, which(a$grp.consistency$sg.harm.id == 1)))
    checkpoint <- records[records$k == k, ]
    stopifnot(nrow(checkpoint) == 1L, checkpoint$n_selected == length(sel),
              abs(checkpoint$unadjusted - md[i]) < 1e-12)
    # Probe two additional independent response directions on the same design
    # to rule out accidental agreement on one realized outcome vector.
    X <- as.matrix(d[c("X1","X2")])
    probes <- cbind(sin(d$id / 7) + d$A * d$X1, (d$id %% 13) / 10 + d$A * d$X2)
    probe_error <- max(vapply(seq_len(ncol(probes)), function(j) {
      ref <- dina_fit(X, probes[,j], d$A, family = "gaussian", n_folds = 2L, seed = z$seeds[1L])
      max(abs(ref$coefficients - crossprod(z$weights[,1:3], probes[,j])))
    }, numeric(1)))
    clinical <- dina_analytic_clinical(dina_analytic_cells(d), all_masks)
    reference <- matrix(0, nrow(d), nrow(all_masks))
    point <- rep(NA_real_, nrow(all_masks))
    pc <- getFromNamespace(".consistency_glm_pieces", "forestsearch")
    for (j in seq_len(nrow(all_masks))) {
      mem <- membership(all_masks[j, ], d)
      if (!length(mem)) {
        reference[,j] <- NA_real_
        next
      }
      r <- pc(d[mem,], outcome_type = "continuous", effect_measure = "MD",
              treat.name = "A", outcome.name = "Y", adverse_outcome = TRUE)
      stopifnot(!is.null(r))
      point[j] <- r$beta_hat
      reference[mem,j] <- r$dfbeta
    }
    raw_gram <- crossprod(reference)
    ok <- is.finite(raw_gram)
    stopifnot(all(ok == is.finite(clinical$covariance)), length(sel) > 0,
              sum(colSums(is.finite(reference)) == 0) == sum(rowSums(all_masks) == 0))
    errs <- c(coefficient_error = max(abs(b - native$coefficients)),
      probe_error = probe_error, discovery_score_error = max(abs(tab$tau_hat - tau[permitted])),
      clinical_ranking_error = max(abs(tab$sel_effect - md[permitted])),
      clinical_point_error = max(abs(point - clinical$beta), na.rm = TRUE),
      clinical_gram_error = max(abs(raw_gram[ok] - clinical$covariance[ok])),
      operator_within_cell_range = z$cell_range)
    stopifnot(all(errs < 1e-10))
    data.frame(k, replicate_id = 1L, native_seed = z$seeds[1L], n = nrow(d),
      baseline_rows = nrow(mask), unique_baseline_sets = nrow(unique(mask)),
      discovery_qualified = sum(permitted), clinical_qualified = length(admitted),
      winner_row = i, winner = family$label[i], winner_n = length(sel),
      empty_complement_rules = sum(rowSums(1L - mask) == 0L),
      finite_gram_entries = sum(ok), as.list(errs), row.names = NULL)
  })
  out <- do.call(rbind, checks)
  dir.create(file.path(directory,"results"), recursive = TRUE, showWarnings = FALSE)
  dina_analytic_csv(out, file.path(directory,"results","operator_checks.csv"))
  print(out, row.names = FALSE)

  # Fixed response probes on the k=0 design. Give the seven linear
  # coordinates prescribed values while keeping the orthogonal residual.
  # These exercise screening and nonselection beyond the three realized trials.
  z <- inputs$fixtures[[2L]]
  wanted <- rbind(mixed_discovery_clinical = c(-0.5,4,0, 1,-2,6,1),
                  discovery_closed = c(-2,0,0, 1,-2,6,1))
  gates <- lapply(seq_len(nrow(wanted)), function(j) {
    d <- z$d
    W <- z$weights
    decomp <- qr(W)
    stopifnot(decomp$rank == ncol(W))
    change <- wanted[j,] - crossprod(W,d$Y)
    d$Y <- as.vector(d$Y + qr.Q(decomp) %*% forwardsolve(t(qr.R(decomp)), change[decomp$pivot]))
    md <- as.vector(inputs$frac %*% wanted[j,4:7])
    tau <- as.vector(inputs$frac %*% cbind(1, as.matrix(strata[c("X1","X2")])) %*% wanted[j,1:3])
    keep <- tau >= 0
    admitted <- which(keep & md >= 0)
    args <- learner_table1_args(d, "DINA", z$seeds)
    args$calibration <- NULL
    native <- do.call(forestsearch, args)
    observed <- which(native$grp.consistency$sg.harm.id == 1L)
    frozen_negative <- 0L
    if (length(admitted)) {
      win <- admitted[which.max(md[admitted])]
      tab <- native$grp.consistency$out_sg$candidates
      stopifnot(identical(observed, membership(mask[win,], d)),
                identical(labels(tab), family$label[keep]),
                native$mr_inference$n_family == sum(keep), any(tab$sel_effect < 0))
      frozen_negative <- sum(tab$sel_effect < 0)
    } else stopifnot(!length(observed))
    data.frame(case = rownames(wanted)[j], max_coordinate_error = max(abs(crossprod(W,d$Y) - wanted[j,])),
               discovery_kept = sum(keep), clinical_pass = length(admitted),
               retained_negative_MD = frozen_negative, native_selected_n = length(observed))
  })
  gate_checks <- do.call(rbind,gates)
  stopifnot(all(gate_checks$max_coordinate_error < 1e-11))
  dina_analytic_csv(gate_checks, file.path(directory,"results","operator_gate_checks.csv"))
  print(gate_checks, row.names = FALSE)
}
