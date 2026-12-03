# Six active fixed-candidate methods, or ordinary calibration alone.
# Optional explicit n-subject x draw banks allow paired reproducibility.
mr_exp_analyze <- function(data, candidates, spec, mode=c("joint","ordinary"),
                           M=5000L, B1=1000L, seed=1L, star=NULL, inner=NULL,
                           record_selection=FALSE) {
  mode <- match.arg(mode)
  stopifnot(length(seed)==1L,is.finite(seed),length(M)==1L,M>=2,M==as.integer(M),
            length(B1)==1L,B1>=20,B1==as.integer(B1))
  kind <- RNGkind()
  saved <- get0(".Random.seed",.GlobalEnv,inherits=FALSE)
  on.exit({
    do.call(RNGkind,as.list(kind))
    if(!is.null(saved)) assign(".Random.seed",saved,.GlobalEnv)
    else if(exists(".Random.seed",.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv)
  })
  RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
  stream <- .Random.seed
  n <- nrow(data)
  if(is.null(star)) {
    assign(".Random.seed",parallel::nextRNGSubStream(stream),.GlobalEnv)
    star <- matrix(rnorm(n*B1),n,B1)
  }
  if(is.null(inner)) {
    assign(".Random.seed",parallel::nextRNGSubStream(parallel::nextRNGSubStream(stream)),.GlobalEnv)
    inner <- matrix(rnorm(n*M),n,M)
  }
  stopifnot(is.matrix(inner),is.matrix(star),ncol(inner)==M,ncol(star)==B1,
            nrow(inner)==n,nrow(star)==n,all(is.finite(inner)),all(is.finite(star)))
  fit <- mr_exp_mr_calibration_fit(data,candidates,spec)
  h <- which.max(fit$beta_sub)
  scales <- sqrt(colSums(fit$Psi^2))
  stopifnot(isTRUE(all.equal(unname(scales),unname(c(fit$se_sub,fit$se_comp)),tolerance=1e-12)))
  joint <- mode=="joint"
  if(joint) {
    obs <- mr_exp_mr_calibration_observed(fit,candidates[[h]],M,seed)
  } else {
    set.seed(seed)
    xi <- getFromNamespace(".fs_mr_multipliers","forestsearch")(n,M,"gaussian")
    z <- mr_exp_calibration_bank(fit,matrix(0,n,1),xi,ij=FALSE)
    obs <- list(selected_index=h,sub_mr=z$mr_sub,comp_mr=z$mr_comp,
      sub_selection_bias=z$bias_sub_selection,sub_fixed_bias=z$bias_sub_fixed,
      comp_selection_bias=z$bias_comp_selection,comp_fixed_bias=z$bias_comp_fixed)
  }
  states <- mr_exp_calibration_bank(fit,star,inner,ij=joint,record_selection=record_selection)
  probs <- c(.95,.05,.975,.025)
  qo <- mr_exp_ordinary_quantiles(fit,states,probs)
  ordinary <- mr_exp_ordinary_limits(fit,h,c(obs$sub_mr,obs$comp_mr),qo)
  qi <- sim <- sources <- NULL
  if(joint) {
    roots <- list(selected=states$T_sub,complement=states$T_comp)
    qi <- lapply(roots,function(x) setNames(vapply(probs,function(p)
      mr_exp_mr_calibration_quantile(x,p),numeric(1)),as.character(probs)))
    sim <- mr_exp_mr_calibration_simultaneous(fit,star)
    iv <- mr_exp_mr_calibration_interval_rows(fit,obs,qi,NULL,sim)
    iv$method[iv$method=="Naive unadjusted"] <- "Naive robust Wald"
    iv$method[iv$method=="Nested MR calibrated IJ"] <- "Blocked calibrated IJ"
    sources <- lapply(list(selected=states$ij_sub_source,complement=states$ij_comp_source),
      function(x)table(factor(ifelse(is.na(x),"unavailable",x),
        levels=c("ij","ij_raw","wald_fallback","unavailable"))))
    intervals <- rbind(iv[,names(ordinary)],ordinary)
  } else intervals <- ordinary
  result <- list(intervals=intervals,observed=obs,winner=h,labels=fit$labels,
       coefficients=c(fit$beta_sub,fit$beta_comp),covariance=fit$covariance,
       ordinary_scales=scales,critical=list(ordinary=qo,ij=qi,simultaneous=sim),
       ij_sources=sources,selection_counts=tabulate(states$selected_index,nbins=2),
       returned=sum(!is.na(states$selected_index)),B1=B1,M=M)
  if(record_selection) result$second_layer <- attr(states,"selection_diagnostics")
  result
}
