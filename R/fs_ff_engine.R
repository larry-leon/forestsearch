# Calculation engine of the fixed-family MR functions (fs_ff_*).
#
# The twelve functions below were moved unchanged from the experimental
# engine modules of commit d7273caf (installed package directory, since removed):
#   mr_exp_mr_calibration.R      mr_exp_mr_calibration_validate_bank,
#                                mr_exp_mr_calibration_quantile
#   mr_exp_blocked_calibration.R mr_exp_block_ij, mr_exp_replay_coordinates,
#                                mr_exp_replay_select, mr_exp_calibration_bank,
#                                mr_exp_dispatch_calibration,
#                                mr_exp_calibration_parents,
#                                mr_exp_ordinary_roots,
#                                mr_exp_ordinary_quantiles,
#                                mr_exp_ordinary_limits
#   mr_exp_forest_identifier.R   mr_exp_observed_replay_state
# Formals and bodies are identical to d7273caf, with one exception: the
# parallel worker in mr_exp_dispatch_calibration() takes
# mr_exp_calibration_parents from the forestsearch namespace instead of from
# the environment of the removed experimental interface. The names are kept
# so that identity with d7273caf can be checked (TASK_fs_exact_forest_replay_v02,
# Gate G1.1). Internal; not exported.

#' @importFrom utils getFromNamespace
#' @noRd
NULL

mr_exp_mr_calibration_validate_bank <- function(x, name, n, minimum) {
  if (!is.matrix(x) || !is.numeric(x) || nrow(x) != n ||
      ncol(x) < minimum || any(!is.finite(x))) {
    stop(sprintf("`%s` must be a finite numeric matrix with %d rows and >= %d columns",
                 name, n, minimum), call. = FALSE)
  }
  storage.mode(x) <- "double"
  x
}

mr_exp_mr_calibration_quantile <- function(x, p) {
  x <- x[is.finite(x)]
  if (!length(x) || length(p) != 1L || is.na(p) || p < 0 || p > 1)
    return(NA_real_)
  unname(stats::quantile(x, probs = p, type = 1, names = FALSE))
}

# Finite-bank IJ for one block. Each column contains one target's original
# two-term residual, with NA for draws excluded by that target's usable set.
mr_exp_block_ij <- function(xi, residual, fallback_se) {
  stopifnot(is.matrix(xi),is.matrix(residual),nrow(residual)==ncol(xi),
            length(fallback_se)==ncol(residual))
  ok <- is.finite(residual)
  n <- colSums(ok)
  residual[!ok] <- 0
  denom <- pmax(n,1)
  # The native subtraction uses the original second moment, before centering.
  penalty <- nrow(xi)*colSums(residual^2)/denom^2
  centered <- sweep(residual,2,colSums(residual)/denom,"-")
  centered[!ok] <- 0
  covariance <- sweep(xi %*% centered,2,denom,"/")
  raw <- colSums(covariance^2)
  raw[n<2] <- NA_real_
  corrected <- raw-penalty
  resolve <- getFromNamespace(".fs_mr_se_from_ij","forestsearch")
  resolved <- lapply(seq_along(raw),function(j)
    resolve(list(tilde_V=raw[j],hat_V=corrected[j]),fallback_se[j]))
  data.frame(raw=raw,corrected=corrected,used=vapply(resolved,'[[',0.,"var"),
             se=vapply(resolved,'[[',0.,"se"),source=vapply(resolved,'[[',"","source"),n=n)
}

# Reporting coordinates always occupy the first 2G columns: subgroup then
# induced complement. Optional discovery columns participate only in selection.
# Entries of both influence matrices are on the estimate scale, so crossprod
# with one common bank of N(0,1) subject multipliers gives the joint increments.
mr_exp_replay_coordinates <- function(fit, discovery, banks) {
  G <- length(fit$beta_sub)
  values <- c(fit$beta_sub, fit$beta_comp)
  stopifnot(is.matrix(fit$Psi), G > 0L, length(fit$beta_comp) == G,
            ncol(fit$Psi) == length(values))
  if (is.null(discovery)) {
    return(list(values=values, Psi=fit$Psi, selection_rows=seq_len(G)))
  }
  subject_id <- fit$subject_id
  if (is.null(subject_id)) subject_id <- rownames(fit$Psi)
  subject_id <- as.character(subject_id)
  keys <- names(discovery$value)
  contributions <- discovery$Psi
  if (length(subject_id) != nrow(fit$Psi) || anyNA(subject_id) ||
      any(!nzchar(subject_id)) || anyDuplicated(subject_id) ||
      (!is.null(rownames(fit$Psi)) && !identical(rownames(fit$Psi), subject_id))) {
    stop("Joint replay requires unique, aligned clinical subject IDs")
  }
  if (!is.numeric(discovery$value) || !is.null(dim(discovery$value)) ||
      !length(keys) || anyNA(keys) || any(!nzchar(keys)) || anyDuplicated(keys) ||
      any(!is.finite(discovery$value)) || !is.matrix(contributions) ||
      !is.numeric(contributions) || any(!is.finite(contributions)) ||
      !identical(rownames(contributions), subject_id) ||
      !identical(colnames(contributions), keys)) {
    stop("Discovery estimates and influence columns must be finite, named and subject-aligned")
  }
  for (bank in banks) {
    if (!is.matrix(bank) || !is.numeric(bank) || nrow(bank) != length(subject_id) ||
        any(!is.finite(bank)) ||
        (!is.null(rownames(bank)) && !identical(rownames(bank), subject_id))) {
      stop("Multiplier banks must be finite numeric matrices in clinical subject order")
    }
  }
  list(values=c(values, discovery$value), Psi=cbind(fit$Psi, contributions),
       selection_rows=c(seq_len(G), 2L * G + seq_along(keys)))
}

# The selection state contains G subgroup effects followed by optional
# discovery quantities. The established one-argument selectors still receive
# just the clinical matrix. Joint selectors receive the two matrices separately.
mr_exp_replay_select <- function(select, state, G) {
  if (nrow(state) == G) {
    winners <- select(state)
  } else {
    g <- seq_len(G)
    winners <- select(state[g, , drop=FALSE], state[-g, , drop=FALSE])
  }
  if (!is.atomic(winners) || !is.null(dim(winners)) ||
      !(is.numeric(winners) || (is.logical(winners) && all(is.na(winners)))) ||
      length(winners) != ncol(state) ||
      !all(is.na(winners) | winners %in% seq_len(G))) {
    stop("Selector must return one candidate index or NA per draw")
  }
  winners
}

mr_exp_calibration_bank <- function(fit, star, inner, ij=TRUE, block=32L,
                                    select=function(x) max.col(t(x),ties.method="first"),
                                    record_selection=FALSE, discovery=NULL,
                                    keep_winners=FALSE, parallel_args=NULL) {
  stopifnot(is.matrix(star),is.matrix(inner),nrow(inner)==nrow(fit$Psi),
    nrow(star)==nrow(inner),ncol(star)>0,ncol(inner)>=2,block>=1,
    length(fit$beta_comp)==length(fit$beta_sub))
  joint <- mr_exp_replay_coordinates(fit, discovery, list(star, inner))
  outer <- sweep(crossprod(joint$Psi,star),1,joint$values,"+")
  delta <- crossprod(joint$Psi,inner)
  # The default selector uses base functions only. Its formal default would
  # otherwise capture this invocation, including the banks and full fit.
  if (missing(select)) environment(select) <- baseenv()
  # Inner projections and the complete subject bank are common to every parent.
  shared <- list(coords=joint$values, se=sqrt(colSums(fit$Psi^2)), inner=inner,
                 delta=delta, selection_rows=joint$selection_rows,
                 inner_delta=delta[joint$selection_rows, , drop=FALSE],
                 G=length(fit$beta_sub), ij=ij, block=block, select=select,
                 record_selection=record_selection, keep_winners=keep_winners)
  if (!length(parallel_args) || identical(parallel_args$plan, "sequential"))
    return(do.call(mr_exp_calibration_parents, c(list(outer=outer), shared)))
  mr_exp_dispatch_calibration(outer, shared, parallel_args)
}

# One worker receives only its parent projections and the common inner inputs.
# It resolves the arithmetic from the installed namespace; the coordinator's
# execution frame, native fit and unprojected parent bank never enter a future.
mr_exp_dispatch_calibration <- function(outer, shared, parallel_args) {
  getFromNamespace(".fs_preserve_rng", "forestsearch")()
  # Start fresh workers with the same single-threaded libraries as the package
  # study drivers. The caller's environment and future plan stack are restored.
  threads <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
               "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
  previous <- Sys.getenv(threads, unset=NA_character_)
  old_plan <- future::plan("list")
  on.exit({
    Sys.unsetenv(names(previous)[is.na(previous)])
    if (any(!is.na(previous))) do.call(Sys.setenv, as.list(previous[!is.na(previous)]))
    future::plan(old_plan)
  }, add=TRUE, after=FALSE)
  do.call(Sys.setenv, as.list(setNames(rep("1", length(threads)), threads)))
  n <- ncol(outer)
  if (is.numeric(parallel_args$workers))
    parallel_args$workers <- min(parallel_args$workers, n)
  forestsearch::setup_parallel_SGcons(parallel_args)
  workers <- future::nbrOfWorkers()
  # The native batch_size option is a number of candidates at search time.
  # For calibration it bounds the number of parent columns in a dispatch.
  groups <- parallel::splitIndices(n, min(workers, n))
  cap <- parallel_args$batch_size
  if (!is.null(cap)) {
    if (!is.numeric(cap) || length(cap) != 1L || !is.finite(cap) ||
        cap < 1 || cap != floor(cap))
      stop("parallel_args$batch_size must be a positive integer.", call.=FALSE)
    groups <- unlist(lapply(groups, function(ix)
      unname(split(ix, ceiling(seq_along(ix) / cap)))), recursive=FALSE)
  }
  jobs <- lapply(groups, function(ix) list(index=ix, outer=outer[,ix,drop=FALSE]))
  parts <- doFuture::`%dofuture%`(
    foreach::foreach(job=jobs, .options.future=list(globals="shared", seed=FALSE)), {
      calculate <- utils::getFromNamespace("mr_exp_calibration_parents", "forestsearch")
      list(index=job$index, pid=Sys.getpid(),
           states=do.call(calculate, c(list(outer=job$outer), shared)))
    })
  index <- unlist(lapply(parts, "[[", "index"), use.names=FALSE)
  in_order <- order(index)
  stopifnot(identical(index[in_order], seq_len(n)))
  frames <- lapply(parts, "[[", "states")
  res <- do.call(rbind, frames)[in_order, , drop=FALSE]
  if (shared$keep_winners)
    attr(res, "inner_winners") <- do.call(cbind, lapply(frames, attr, "inner_winners"))[, in_order, drop=FALSE]
  if (shared$record_selection) {
    counts <- lapply(frames, attr, "selection_diagnostics")
    attr(res, "selection_diagnostics") <- list(
      transitions=Reduce("+", lapply(counts, "[[", "transitions")),
      skipped_parents=sum(is.na(res$selected_index)),
      usable_selected=sum(res$n_inner_sub,na.rm=TRUE),
      usable_complement=sum(res$n_inner_comp,na.rm=TRUE))
  }
  attr(res, "parallel_dispatch") <- list(plan=parallel_args$plan, pool_size=workers, coordinator_pid=Sys.getpid(),
    worker_pid=rep(vapply(parts, "[[", integer(1), "pid"),
                   lengths(lapply(parts, "[[", "index")))[in_order])
  res
}

# Both sequential execution and each worker call this same parent calculation.
mr_exp_calibration_parents <- function(outer, coords, se, inner, delta, selection_rows,
                                       inner_delta, G, ij, block, select,
                                       record_selection, keep_winners) {
  outer_selection <- outer[selection_rows, , drop=FALSE]
  m <- seq_len(ncol(inner))
  h <- mr_exp_replay_select(select, outer_selection, G)
  if (keep_winners) inner_winners <- matrix(NA_integer_, ncol(inner), ncol(outer))
  if(record_selection) transitions <- matrix(0,G,G+1L,
    dimnames=list(parent=seq_len(G),child=c(seq_len(G),"none")))
  b <- seq_along(h)
  res <- data.frame(selected_index=h)
  output_fields <- c("mr","bias_selection","bias_fixed","n_inner",
    if(ij) c("raw","corrected","used","se","T"))
  for(tar in c("sub","comp")) {
    for (field in output_fields) res[[paste(tar,field,sep="_")]] <- NA_real_
    if(ij) res[[paste0(tar,"_source")]] <- NA_character_
  }
  for(start in seq(1L,length(h),by=block)) {
    batch <- b[start:min(start+block-1L,length(h))]
    if(ij) {
      residual <- matrix(NA_real_,length(m),2L*length(batch))
      scale <- rep(NA_real_,ncol(residual))
    }
    for(k in seq_along(batch)) {
      j <- batch[k]
      if(is.na(h[j]) && !keep_winners) next
      chosen <- mr_exp_replay_select(select, sweep(inner_delta,1,outer_selection[,j],"+"), G)
      if (keep_winners) inner_winners[,j] <- chosen
      # A child may reopen a discovery gate at a parent with no winner.
      # Its identity is diagnostic; that parent has no reporting coordinate.
      if(is.na(h[j])) next
      if(record_selection) {
        ids <- replace(chosen,is.na(chosen),G+1L)
        transitions[h[j],] <- transitions[h[j],]+tabulate(ids,nbins=G+1L)
      }
      for(target in 1:2) {
        offset <- (target-1L)*G
        id <- h[j]+offset
        ds <- delta[cbind(chosen+offset,m)]
        df <- delta[id,]
        ok <- is.finite(ds) & is.finite(df)
        tar <- c("sub","comp")[target]
        res[[paste0(tar,"_n_inner")]][j] <- sum(ok)
        if(ij) scale[2*k-2+target] <- se[id]
        if(sum(ok)<2L) next
        a <- mean(ds[ok]); f <- mean(df[ok])
        res[[paste0(tar,"_bias_selection")]][j] <- a
        res[[paste0(tar,"_bias_fixed")]][j] <- f
        res[[paste0(tar,"_mr")]][j] <- outer[id,j]-a-f
        if(ij) residual[ok,2*k-2+target] <- (a+f)-ds[ok]-df[ok]
      }
    }
    if(ij) {
      z <- mr_exp_block_ij(inner,residual,scale)
      for(target in 1:2) {
        tar <- c("sub","comp")[target]
        cols <- seq(target,nrow(z),by=2)
        keep <- z$n[cols]>=2 & !is.na(h[batch])
        j <- batch[keep]; cols <- cols[keep]
        for(field in c("raw","corrected","used","se","source"))
          res[[paste(tar,field,sep="_")]][j] <- z[[field]][cols]
        id <- h[j]+(target-1L)*G
        res[[paste0(tar,"_T")]][j] <- (res[[paste0(tar,"_mr")]][j]-coords[id])/z$se[cols]
      }
    }
  }
  # Preserve the established record names used in the native state bank.
  for(tar in c("sub","comp")) {
    nm <- names(res)
    nm[nm==paste0(tar,"_mr")] <- paste0("mr_",tar)
    nm[nm==paste0(tar,"_T")] <- paste0("T_",tar)
    nm[nm==paste0(tar,"_n_inner")] <- paste0("n_inner_",tar)
    for(s in c("selection","fixed")) nm[nm==paste0(tar,"_bias_",s)] <- paste("bias",tar,s,sep="_")
    for(s in c("raw","corrected","used","se","source")) nm[nm==paste(tar,s,sep="_")] <- paste("ij",tar,s,sep="_")
    names(res) <- nm
  }
  if(record_selection) attr(res,"selection_diagnostics") <- list(
    transitions=transitions, skipped_parents=sum(is.na(h)),
    usable_selected=sum(res$n_inner_sub,na.rm=TRUE),
    usable_complement=sum(res$n_inner_comp,na.rm=TRUE))
  if (keep_winners) attr(res, "inner_winners") <- inner_winners
  res
}

# Frozen influences supply the robust scale for the child-selected coordinate.
mr_exp_ordinary_roots <- function(fit, states) {
  h <- states$selected_index
  scales <- sqrt(colSums(fit$Psi^2))
  groups <- length(fit$beta_sub)
  list(selected=(states$mr_sub-fit$beta_sub[h])/scales[h],
       complement=(states$mr_comp-fit$beta_comp[h])/scales[groups+h])
}

mr_exp_ordinary_quantiles <- function(fit, states, probs=c(.95,.05,.975,.025)) {
  lapply(mr_exp_ordinary_roots(fit, states),function(x) setNames(vapply(probs,function(p)
    mr_exp_mr_calibration_quantile(x,p),numeric(1)),as.character(probs)))
}

# Standalone ordinary bounds use only the MR point and fitted ordinary SE.
mr_exp_ordinary_limits <- function(fit,h,mr,q) {
  scales <- sqrt(colSums(fit$Psi^2))
  lapply(seq_along(q),function(i) {
    se <- scales[h+(i-1L)*length(fit$beta_sub)]
    v <- as.numeric(mr[i]-se*q[[i]])
    data.frame(target=names(q)[i],method="Ordinary robust-SE MR",
      lower_95=v[1],upper_95=v[2],lower_95_two_sided=v[3],upper_95_two_sided=v[4])
  }) |> do.call(what=rbind)
}


# The native observation allows zero or one usable draw. Calibration parents
# retain the separate two-usable-inner-draw rule in mr_exp_calibration_bank().
mr_exp_observed_replay_state <- function(fit, selector, h, observed_bank,
                                         discovery=NULL, keep_winners=FALSE,
                                         record_selection=FALSE) {
  n <- nrow(fit$Psi)
  G <- length(fit$beta_sub)
  observed <- mr_exp_calibration_bank(fit,matrix(0,n,1),observed_bank,
                                      select=selector,record_selection=record_selection,
                                      discovery=discovery,keep_winners=TRUE)
  # The blocked calibration-state contract requires two usable inner draws.
  # At the observation, retain the package's separate finite-bank convention:
  # one usable draw still defines the two means; zero usable complement draws
  # leave a fitted complement at its unadjusted center with Wald fallback.
  if(any(c(observed$n_inner_sub,observed$n_inner_comp)<2L)) {
    native <- asNamespace("forestsearch")
    increments <- crossprod(fit$Psi,observed_bank)
    winners <- attr(observed, "inner_winners")[,1L]
    for(j in 1:2) {
      suffix <- c("sub","comp")[j]
      if(observed[[paste0("n_inner_",suffix)]]>=2L) next
      offset <- (j-1L)*G
      id <- h+offset
      if(!is.finite(c(fit$beta_sub,fit$beta_comp)[id])) next
      selected <- increments[cbind(winners+offset,seq_along(winners))]
      fixed <- increments[id,]
      ok <- which(is.finite(selected) & is.finite(fixed))
      a <- mean(selected[ok]); b <- mean(fixed[ok])
      observed[[paste0("bias_",suffix,"_selection")]] <- a
      observed[[paste0("bias_",suffix,"_fixed")]] <- b
      observed[[paste0("mr_",suffix)]] <- if(length(ok)) c(fit$beta_sub,fit$beta_comp)[id]-a-b else
        if(j==2L) fit$beta_comp[h] else NA_real_
      ij <- native$.fs_mr_ij_var(observed_bank,a+b-selected-fixed,ok)
      v <- native$.fs_mr_se_from_ij(ij,c(fit$se_sub,fit$se_comp)[id])
      observed[[paste0("ij_",suffix,"_used")]] <- v$var
      observed[[paste0("ij_",suffix,"_se")]] <- v$se
      observed[[paste0("ij_",suffix,"_source")]] <- v$source
    }
  }
  if (!keep_winners) attr(observed, "inner_winners") <- NULL
  observed
}
