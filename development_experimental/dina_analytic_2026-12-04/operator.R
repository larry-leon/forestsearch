# Conditional Gaussian operator for the native Table 1 DINA configuration.
# Run from the repository root. No learner is refitted in numerical integration.
dina_analytic_strata <- data.frame(stratum = c("11", "10", "01", "00"),
  X1 = c(1L, 1L, 0L, 0L), X2 = c(1L, 0L, 1L, 0L), size = c(20L, 40L, 80L, 260L))

dina_analytic_operator <- function(d, folds) {
  v <- cbind(1, as.matrix(d[c("X1","X2")]))
  b <- matrix(0, nrow(d), 3)
  fold_id <- integer(nrow(d))
  for (f in seq_along(folds$test)) {
    train <- folds$train[[f]]
    test <- folds$test[[f]]
    tr <- v[train, , drop = FALSE]
    va <- v[test, , drop = FALSE]
    stopifnot(qr(tr)$rank == 3L)
    pf <- glm.fit(tr, d$A[train], family = binomial())
    stopifnot(pf$converged, pf$rank == 3L)
    p <- pmax(1e-8, pmin(1 - 1e-8, binomial()$linkinv(drop(va %*% pf$coefficients))))
    z <- va * (d$A[test] - p)
    stopifnot(qr(z)$rank == 3L)
    # Map validation outcomes minus training-fitted marginal outcome offset
    # to the fold's three Gaussian step-2 coefficients, in subject order.
    g <- solve(crossprod(z), t(z))
    h <- solve(crossprod(tr), t(tr))
    b[test, ] <- b[test, ] + t(g)
    b[train, ] <- b[train, ] - t(g %*% va %*% h)
    fold_id[test] <- f
  }
  b <- b / length(folds$test)
  stratum <- paste0(d$X1,d$X2)
  md <- vapply(dina_analytic_strata$stratum, function(s) {
    hit <- stratum == s
    stopifnot(sum(hit & d$A == 1L) == sum(hit & d$A == 0L))
    hit * (2 * d$A - 1) * 2 / sum(hit)
  }, numeric(nrow(d)))
  op <- cbind(b, md)
  colnames(op) <- c("b0", "b1", "b2", paste0("d",dina_analytic_strata$stratum))
  list(weights = op, fold = fold_id)
}

# Preserve the native loop order even when rules with different covariate
# descriptions define the same set. The clinical rank uses its first maximum.
dina_analytic_family <- function() {
  strata <- dina_analytic_strata
  cuts <- expand.grid(q = 0:1, direction = c("left","right"),
                      variable = c("X1","X2"), stringsAsFactors = FALSE)
  masks <- mapply(function(v,z,q) if (z == "left") strata[[v]] <= q else strata[[v]] >= q,
                  cuts$variable, cuts$direction, cuts$q)
  labels <- paste(cuts$variable, ifelse(cuts$direction == "left", "<=", ">="), cuts$q)
  pairs <- expand.grid(second = 5:8, first = 1:4)
  all_masks <- t(cbind(masks, masks[, pairs$first] & masks[, pairs$second]))
  all_labels <- c(labels, paste(labels[pairs$first], labels[pairs$second], sep = " & "))
  keep <- as.vector(all_masks %*% strata$size) >= 60L
  mask <- 1L * all_masks[keep, , drop = FALSE]
  colnames(mask) <- paste0("s", strata$stratum)
  data.frame(row = seq_len(nrow(mask)), label = all_labels[keep], mask, check.names = FALSE)
}

# Eight stratum-by-arm sufficient statistics feed all fitted leverages, MDs
# and cross-products, including exact duplicated and complementary columns.
dina_analytic_clinical <- function(cells, mask) {
  nmask <- nrow(mask)
  point <- numeric(nmask)
  cov <- matrix(0, nmask, nmask)
  valid <- rowSums(mask) > 0L
  for (arm in 0:1) {
    c <- cells[cells$A == arm, ]
    cols <- match(c$stratum, dina_analytic_strata$stratum)
    m <- mask[, cols, drop = FALSE]
    n <- as.vector(m %*% c$n)
    valid <- valid & n >= 3L
    avg <- as.vector(m %*% (c$n * c$mean)) / pmax(1L, n)
    point <- point + (2 * arm - 1) * avg
    weight <- m / pmax(1L, n - 1L)
    between <- weight * sweep(matrix(c$mean, nmask, nrow(c), byrow = TRUE), 1L, avg, "-")
    cov <- cov + tcrossprod(sweep(weight, 2L, sqrt(c$ss), "*")) +
      tcrossprod(sweep(between, 2L, sqrt(c$n), "*"))
  }
  valid <- valid & is.finite(diag(cov)) & diag(cov) > 0
  point[!valid] <- NA_real_
  cov[!valid, ] <- cov[, !valid] <- NA_real_
  list(beta = point, covariance = cov)
}

dina_analytic_cells <- function(d) {
  rows <- split(seq_len(nrow(d)), interaction(d$X1, d$X2, d$A, drop = TRUE))
  do.call(rbind, lapply(rows, function(i) {
    y <- d$Y[i]
    data.frame(stratum = paste0(d$X1[i[1L]],d$X2[i[1L]]), A = d$A[i[1L]], n = length(i),
               mean = mean(y), ss = sum((y - mean(y))^2))
  }))
}

dina_analytic_csv <- function(x, path) {
  for (j in names(x)) if (is.double(x[[j]])) x[[j]] <- sprintf("%.17g", x[[j]])
  tmp <- tempfile(".operator-", tmpdir = dirname(path))
  on.exit(unlink(tmp))
  write.csv(x, tmp, row.names = FALSE, na = "")
  if (!file.rename(tmp, path)) stop("Could not publish ", path)
}

dina_analytic_export <- function(directory) {
  base <- "development_experimental/learner_table1_2026-12-03"
  source(file.path(base, "trial.R"), local = TRUE)
  strata <- dina_analytic_strata
  family <- dina_analytic_family()
  mask <- as.matrix(family[paste0("s", strata$stratum)])
  stopifnot(nrow(mask) == 22L, nrow(unique(mask)) == 7L)
  sz <- as.vector(mask %*% strata$size)
  frac <- sweep(mask, 2L, strata$size, "*") / sz
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(681203L)
  stream <- .Random.seed
  designs <- means <- covs <- fixtures <- list()
  for (k in -1:1) {
    trial <- learner_table1_generate(k, stream)
    seeds <- learner_table1_seeds(k, 1L, "DINA")
    d <- trial$observed
    folds <- getFromNamespace(".dina_make_folds", "forestsearch")(nrow(d), 2L, seeds[1L])
    op <- dina_analytic_operator(d, folds)
    stratum <- paste0(d$X1,d$X2)
    weights <- op$weights
    block <- split(seq_len(nrow(d)), interaction(stratum, d$A, op$fold))
    cell_range <- max(vapply(block, function(ii) max(apply(weights[ii,,drop=FALSE],2L,function(x)
      diff(range(x)))), numeric(1)))
    stopifnot(cell_range < 1e-12)
    designs[[length(designs)+1L]] <- data.frame(k, id = d$id, stratum, A = d$A,
                                                fold = op$fold, weights, row.names = NULL)
    mean_vector <- as.vector(crossprod(weights, d$A * trial$gamma))
    cov <- 100 * crossprod(weights)
    coordinate <- colnames(weights)
    means[[length(means)+1L]] <- data.frame(k, coordinate, mean = mean_vector)
    covs[[length(covs)+1L]] <- data.frame(k, expand.grid(row = coordinate, column = coordinate,
       stringsAsFactors = FALSE), value = as.vector(cov))
    fixtures[[length(fixtures)+1L]] <- list(k = k, d = d, weights = weights, seeds = seeds,
                                            cell_range = cell_range, trial = trial)
    stream <- parallel::nextRNGStream(stream)
  }
  dest <- file.path(directory, "inputs")
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  dina_analytic_csv(family, file.path(dest, "family.csv"))
  dina_analytic_csv(do.call(rbind,designs), file.path(dest, "design.csv"))
  dina_analytic_csv(do.call(rbind,means), file.path(dest, "means.csv"))
  dina_analytic_csv(do.call(rbind,covs), file.path(dest, "covariance.csv"))
  list(fixtures = fixtures, family = family, mask = mask, frac = frac)
}

if (sys.nframe() == 0L) {
  directory <- "development_experimental/dina_analytic_2026-12-04"
  stopifnot(normalizePath(".") == normalizePath("~/Documents/GitHub/forestsearch"),
            system2("git", c("branch","--show-current"), stdout = TRUE) == "experimental/mr-development")
  pkgload::load_all(".", quiet = TRUE)
  inputs <- dina_analytic_export(directory)
  source(file.path(directory, "check_operator.R"), local = TRUE)
  dina_analytic_check(inputs, directory)
}
