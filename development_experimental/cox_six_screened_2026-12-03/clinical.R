# Standalone observed-trial interface. Call after loading forestsearch and mr_exp.
six_family <- function(df) {
  x <- df$x1==1; y <- df$x2==1
  stopifnot(all(df$x1 %in% 0:1),all(df$x2 %in% 0:1))
  ids <- lapply(list(g1=x,g2=y,g3=!x,g4=!y,g5=!x & y,g6=!x & !y),which)
  if(any(lengths(ids)<60L)) stop("A prespecified subgroup has fewer than 60 subjects")
  stopifnot(!anyDuplicated(vapply(ids,paste,collapse=",",FUN.VALUE="")))
  ids
}

six_fit <- function(df) {
  spec <- list(outcome_type="survival",effect_measure="HR",treat.name="A",
               outcome.name="time",event.name="event",adverse_outcome=TRUE)
  fit <- mr_exp_forest_fit(df,six_family(df),spec)
  raw <- fit$Psi
  type <- interaction(df$x1,df$x2,df$A,drop=TRUE)
  for(ix in split(seq_len(nrow(df)),type)) {
    n <- length(ix)
    stopifnot(n>=2L)
    fit$Psi[ix,] <- sweep(raw[ix,,drop=FALSE],2,colMeans(raw[ix,,drop=FALSE])) * sqrt(n/(n-1))
  }
  fit$covariance <- crossprod(fit$Psi)
  se <- sqrt(diag(fit$covariance))
  fit$se_sub <- unname(se[1:6]); fit$se_comp <- unname(se[7:12])
  fit
}
six_selector <- function(threshold) {
  force(threshold)
  function(b) {
    ok <- is.finite(b) & is.finite(threshold) & b>=threshold
    b[!ok] <- -Inf
    h <- max.col(t(b),ties.method="first")
    h[colSums(ok)==0L] <- NA_integer_
    h
  }
}
six_sim <- function(psi,bank) {
  se <- sqrt(colSums(psi^2))
  if(any(!is.finite(se)|se<=0)) return(rep(NA_real_,3))
  z <- crossprod(psi,bank)/se
  c(quantile(apply(z,2,max),.95,type=1,names=FALSE),
    -quantile(apply(z,2,min),.05,type=1,names=FALSE),
    quantile(apply(abs(z),2,max),.95,type=1,names=FALSE))
}
six_analyze <- function(df,obsbank,star,inner) {
  fit <- six_fit(df)
  threshold <- qnorm(.95)*fit$se_sub
  select <- six_selector(threshold)
  h <- select(matrix(fit$beta_sub,ncol=1))
  out <- list(h=h,beta=c(fit$beta_sub,fit$beta_comp),V=fit$covariance,
              passed=sum(is.finite(fit$beta_sub)&fit$beta_sub>=threshold,na.rm=TRUE))
  if(is.na(h)) return(out)
  z <- mr_exp_forest_layers(fit,select,obsbank,star,inner)
  intervals <- z$intervals
  # One simultaneous benchmark per reporting family: six candidate coefficients
  # for the winner and six complementary coefficients for its induced complement.
  for(t in c("selected","complement")) {
    sub <- t=="selected"; which_cols <- if(sub) 1:6 else 7:12
    limits <- six_sim(fit$Psi[,which_cols,drop=FALSE],star)
    se <- if(sub) fit$se_sub[h] else fit$se_comp[h]
    for(m in c("Simultaneous","MR-shifted simultaneous")) {
      at <- intervals$target==t & intervals$method==m
      center <- if(m=="Simultaneous") out$beta[which_cols[h]] else
        if(sub) z$observed$mr_sub else z$observed$mr_comp
      intervals[at,c("lower_95","upper_95","lower_95_two_sided","upper_95_two_sided")] <-
        as.list(center+se*c(-limits[1],limits[2],-limits[3],limits[3]))
    }
  }
  st <- z$states; tr <- attr(st,"selection_diagnostics")
  sources <- function(x) as.integer(table(factor(x,levels=c("ij","ij_raw","wald_fallback"))))
  out$intervals <- intervals; out$observed <- z$observed
  attr(out$observed,"selection_diagnostics") <- NULL
  out$diagnostics <- c(outer_attempt=nrow(st),outer_success=sum(!is.na(st$selected_index)),
    outer_switch=sum(st$selected_index!=h,na.rm=TRUE),inner_attempt=sum(tr$transitions),
    inner_success=sum(tr$transitions[,1:6]),inner_sub=tr$usable_selected,inner_comp=tr$usable_complement,
    finite_ij_sub=sum(is.finite(st$T_sub)),finite_ij_comp=sum(is.finite(st$T_comp)),
    finite_ord_sub=sum(is.finite(st$mr_sub)),finite_ord_comp=sum(is.finite(st$mr_comp)),
    setNames(sources(st$ij_sub_source),c("sub_ij","sub_raw","sub_wald")),
    setNames(sources(st$ij_comp_source),c("comp_ij","comp_raw","comp_wald")))
  out$child_winners <- tr$transitions
  out
}
