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

# Selector receives a candidate-by-draw matrix of perturbed coefficients.
# It returns one candidate index per draw, or NA for no winner. The pilot uses
# the existing fixed-family max-effect/first-tie convention at both levels.
mr_exp_calibration_bank <- function(fit, star, inner, ij=TRUE, block=32L,
                                    select=function(x) max.col(t(x),ties.method="first"),
                                    record_selection=FALSE) {
  stopifnot(is.matrix(star),is.matrix(inner),nrow(inner)==nrow(fit$Psi),
    nrow(star)==nrow(inner),ncol(star)>0,ncol(inner)>=2,block>=1,
    length(fit$beta_comp)==length(fit$beta_sub))
  G <- length(fit$beta_sub)
  coords <- c(fit$beta_sub,fit$beta_comp)
  se <- sqrt(colSums(fit$Psi^2))
  stopifnot(ncol(fit$Psi)==2L*G)
  outer <- sweep(crossprod(fit$Psi,star),1,coords,"+")
  delta <- crossprod(fit$Psi,inner)
  g <- seq_len(G)
  m <- seq_len(ncol(inner))
  h <- select(outer[g,,drop=FALSE])
  stopifnot(length(h)==ncol(star),all(is.na(h) | h %in% g))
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
      if(is.na(h[j])) next
      chosen <- select(sweep(delta[g,,drop=FALSE],1,outer[g,j],"+"))
      stopifnot(length(chosen)==length(m),all(is.na(chosen) | chosen %in% g))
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
  res
}

# Frozen influences supply the robust scale for the child-selected coordinate.
mr_exp_ordinary_quantiles <- function(fit, states, probs=c(.95,.05,.975,.025)) {
  h <- states$selected_index
  scales <- sqrt(colSums(fit$Psi^2))
  groups <- length(fit$beta_sub)
  roots <- list(selected=(states$mr_sub-fit$beta_sub[h])/scales[h],
                complement=(states$mr_comp-fit$beta_comp[h])/scales[groups+h])
  lapply(roots,function(x) setNames(vapply(probs,function(p)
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
