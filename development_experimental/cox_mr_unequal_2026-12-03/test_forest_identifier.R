# Focused conformance checks, using one reserved pilot dataset.
pkgload::load_all(".",quiet=TRUE)
dev <- "development_experimental"
study <- file.path(dev,"cox_mr_unequal_2026-12-03")
for(f in c("mr_exp_parallel","mr_exp_blocked_calibration","mr_exp_analyze",
           "mr_exp_mr_calibration","mr_exp_forest_identifier"))
  source(file.path(dev,"mr_exp",paste0(f,".R")))
native <- asNamespace("forestsearch")
source(file.path(dev,"cox_mr_coverage_2026-12-03","cox_fixed_design.R"))
cfg <- jsonlite::fromJSON(file.path(study,"configuration.json"),simplifyVector=FALSE)
dat <- mr_exp_cox_trial("plus1",mr_exp_make_rng_streams(8604,cfg$seed)[[8604]],cfg,256,64)
df <- dat$data[,c("id","A","time","event","x1","x2")]
n <- nrow(df); B <- ncol(dat$star); M <- ncol(dat$inner)
RNGkind("L'Ecuyer-CMRG"); set.seed(dat$seed)
obsbank <- native$.fs_mr_multipliers(n,M,"gaussian")
tol <- function(a,b) {
  stopifnot(identical(unname(is.na(a)),unname(is.na(b))),all(abs(a-b)<1e-10,na.rm=TRUE))
}
ref_args <- list(df.analysis=df,confounders.name=c("x1","x2"),outcome.name="time",event.name="event",
  treat.name="A",id.name="id",sg_focus="maxeffCons",hr.threshold=1.01,hr.consistency=1,
  pconsistency.threshold=.5,consistency_method="resample",use_twostage=FALSE,stop_threshold=NULL,
  max_subgroups_search=Inf,d0.min=0,d1.min=0,n.min=35,maxk=2,minp=.025,quiet=TRUE,details=FALSE,
  parallel_args=list(plan="sequential",workers=1,show_message=FALSE))
# A record from the public identifier, including observed membership. For the
# binary test outcome, the observed event indicator is used as an ordinary binary response.
for(model in c("Cox","logistic")) {
  spec <- mr_exp_cox_spec; ref <- ref_args
  if(model=="logistic") {
    spec$outcome_type<-"binary"; spec$outcome.name<-"event"; spec$effect_measure<-"OR"
    ref$outcome_type<-"binary"; ref$outcome.name<-"event"; ref$effect_measure<-"OR"
    ref$adverse_outcome<-TRUE
  }
  two <- mr_exp_forest_fit(df,dat$candidates,spec)
  select <- mr_exp_forest_selector(two,c(1,1),"maxeff")
  ans <- mr_exp_forest_layers(two,select,obsbank,dat$star,dat$inner)
  ref2 <- mr_exp_analyze(df,dat$candidates,spec,M=M,B1=B,seed=dat$seed,star=dat$star,inner=dat$inner)
  fields <- c("lower_95","upper_95","lower_95_two_sided","upper_95_two_sided")
  stopifnot(ans$winner==ref2$winner)
  tol(unname(as.matrix(ans$intervals[fields])),unname(as.matrix(ref2$intervals[fields])))
  live <- do.call(forestsearch,ref)
  out <- mr_exp_forest_analyze(df,c("x1","x2"),spec,obsbank,dat$star,dat$inner,
       n.min=35,maxk=2,effect_floor=log(1.01),consistency_floor=0,p_star=.5)
  h <- out$winner; fit <- out$fit; G <- length(fit$beta_sub); g <- seq_len(G)
  stopifnot(G==8L,setequal(which(live$grp.consistency$sg.harm.id==1L),fit$candidates[[h]]),
            setequal(fit$complement_members[[h]],setdiff(seq_len(n),fit$candidates[[h]])))
  key <- out$family$ledger$K[out$family$ledger$status=="eligible"]
  # Independent scalar application of public sort order among actual rounded passers.
  winner <- function(v) {
    p <- round(pmax(0,2*pnorm(v/fit$se_sub)-1),2)
    idx <- which(v>log(1.01) & p>=.5)
    if(!length(idx)) NA_integer_ else idx[order(-v[idx],key[idx],idx)[1]]
  }
  outer <- c(fit$beta_sub,fit$beta_comp)+crossprod(fit$Psi,dat$star)
  inner <- crossprod(fit$Psi,dat$inner)
  parents <- apply(outer[g,,drop=FALSE],2,winner)
  stopifnot(identical(unname(parents),unname(out$states$selected_index)))
  transitions <- matrix(0,G,G+1)
  for(j in which(!is.na(parents))) {
    ids <- apply(outer[g,j]+inner[g,,drop=FALSE],2,winner)
    hstar <- parents[j]; transitions[hstar,] <- transitions[hstar,]+tabulate(
      replace(ids,is.na(ids),G+1L),nbins=G+1L)
    for(tar in c("sub","comp")) {
      offset <- if(tar=="sub") 0 else G
      v <- inner[cbind(ids+offset,seq_len(M))]; fixed <- inner[hstar+offset,]
      ok <- which(is.finite(v) & is.finite(fixed)); used <- length(ok)
      stopifnot(used==out$states[[paste0("n_inner_",tar)]][j])
      if(used<2) next
      b <- mean(v[ok])+mean(fixed[ok]); mr <- outer[hstar+offset,j]-b
      ij <- native$.fs_mr_ij_var(dat$inner,b-v-fixed,ok)
      scale <- native$.fs_mr_se_from_ij(ij,c(fit$se_sub,fit$se_comp)[hstar+offset])
      parent <- c(fit$beta_sub,fit$beta_comp)[hstar+offset]
      tol(mr,out$states[[paste0("mr_",tar)]][j])
      tol((mr-parent)/scale$se,out$states[[paste0("T_",tar)]][j])
    }
  }
  stopifnot(all(transitions==attr(out$states,"selection_diagnostics")$transitions))
  a <- native$fs_mr_inference(df,fit$candidates,selected_members=fit$candidates[[h]],spec=spec,
    admission=live$admission,reselection="maxeff",draws=M,seed=dat$seed,multiplier="gaussian",
    include_complement=TRUE,ci_method="ij",ij_residual="two_term")
  for(tar in c("sub","comp")) {
    target <- if(tar=="sub") a else a$complement
    tol(log(target$debiased$est),out$observed[[paste0("mr_",tar)]])
    tol(target$debiased$se_ij,out$observed[[paste0("ij_",tar,"_se")]])
  }
  failed <- which((round(pmax(0,2*pnorm(fit$beta_sub/fit$se_sub)-1),2)<.5) | fit$beta_sub<=log(1.01))
  reentered <- sum(parents %in% failed)+sum(transitions[,failed,drop=FALSE])
  stopifnot(reentered>0)
  cat(sprintf("%s: public winner %s (%d subjects); 8 eligible candidates; all %d outer states and every inner winner/usable target root verified. %d selections of originally rejected candidates. Native observed MR/IJ and all 12 unscreened interval rows agree.\n",
       model,fit$labels[h],length(fit$candidates[[h]]),B,reentered))
}
# Actual boundaries: strict effect gate; rounded rather than exact p-star.
f <- list(beta_sub=c(0,0),se_sub=c(1,1),candidates=list(1:8,1:9))
s <- mr_exp_forest_selector(f,c(2L,1L),effect_floor=1,consistency_floor=-10,p_star=.5)
stopifnot(is.na(s(matrix(c(1,1),2))),s(matrix(c(1.1,1.1),2))==2L)
s <- mr_exp_forest_selector(f,c(1L,1L),effect_floor=-5,consistency_floor=0,p_star=.90,digits=2)
stopifnot(is.na(s(matrix(rep(qnorm((1+.8949)/2),2),2))),
          s(matrix(c(qnorm((1+.8951)/2),-1),2))==1L)
collision <- f; collision$candidates<-list(1:8,2:9)
independent <- mr_exp_forest_selector(collision,c(1,1),effect_floor=0,consistency_floor=0,p_star=.5)
stopifnot(identical(independent(cbind(c(4,3),c(3,4),c(4,4))),c(1L,2L,1L)))
# Deliberately sparse multiplier banks exercise observed and calibration masking.
fit <- mr_exp_forest_fit(df,dat$candidates,mr_exp_cox_spec)
s <- mr_exp_forest_selector(fit,c(1,1),"maxeffCons",effect_floor=-5,consistency_floor=-4,p_star=.5)
G <- 2; p <- fit$Psi[,1]+fit$Psi[,2]
force_down <- -1000*p
no <- matrix(force_down,n,M); zero <- matrix(0,n,B)
z <- mr_exp_forest_layers(fit,s,no,zero,no)
stopifnot(all(z$states$n_inner_sub==0),z$observed$n_inner_comp==0,
 is.na(z$observed$mr_sub),z$observed$mr_comp==fit$beta_comp[z$winner],
 z$observed$ij_comp_source=="wald_fallback")
one <- no; one[,1]<-0
z1 <- mr_exp_forest_layers(fit,s,one,zero,one)
stopifnot(z1$observed$n_inner_sub==1,z1$observed$ij_sub_source=="wald_fallback",
          all(is.na(z1$states$T_sub)),is.finite(z1$observed$mr_sub))
none <- mr_exp_forest_selector(fit,c(1,1),effect_floor=100,consistency_floor=0,p_star=.5)
stopifnot(mr_exp_forest_layers(fit,none,one,zero,one)$status=="no_observed_winner")
missing <- fit
missing$beta_comp[2] <- missing$se_comp[2] <- NA_real_; missing$Psi[,4]<-NA_real_
m <- mr_exp_forest_layers(missing,s,obsbank,dat$star,dat$inner)
stopifnot(!m$full_family_available,any(m$states$n_inner_comp<m$states$n_inner_sub,na.rm=TRUE))
# The J grid uses the package's empirical quantile convention in both directions.
d <- df; d$age_index<-seq_len(n)
ff <- mr_exp_forest_family(d,"age_index",1L,0L,0,"maxeff",jcuts=list(age_index=2L))
stopifnot(identical(unname(ff$cut_expressions),c("age_index <= 167","age_index <= 334")))
raw <- mr_exp_forest_family(d,"age_index",1L,0L,0,"maxeff",jcuts=list(age_index=2L),
  cut_args=list(collapse_cuts=FALSE))
stopifnot(identical(unname(raw$cut_expressions),c("age_index <= 167.3","age_index <= 333.7")))
expected <- lapply(c(167,334),function(cut) which(d$age_index<=cut))
stopifnot(length(ff$candidates)==4L,all(vapply(expected,function(ix)
 any(vapply(ff$candidates,setequal,logical(1),y=ix)) &&
 any(vapply(ff$candidates,setequal,logical(1),y=setdiff(seq_len(n),ix))),logical(1))))
cat("PASS: strict floor, rounded Pcons, fewest-cut tie, no winner, zero/one usable draws, missing complement, distinct equal-size candidates, two empirical quantile cuts in both directions.\n")
