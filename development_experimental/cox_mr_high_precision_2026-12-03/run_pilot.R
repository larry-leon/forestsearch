# Run from the forestsearch root. Arguments: output_directory, replay|probe|production.
args <- commandArgs(TRUE)
stopifnot(length(args)==2, args[2] %in% c("replay","probe","production"))
out <- args[1]
mode <- args[2]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
prior <- "development_experimental/cox_mr_calibration_2026-12-03"
pkgload::load_all(".", quiet=TRUE)
source("development_experimental/mr_exp/mr_exp_parallel.R")
source("development_experimental/mr_exp/mr_exp_mr_calibration.R")
config <- jsonlite::fromJSON(file.path(prior,"campaign_config.json"),simplifyVector=FALSE)
streams <- readRDS(file.path(prior,"raw_run/rng_streams.rds"))
ids <- subset(read.csv(file.path(prior,"rng_seed_map.csv")), trial_id<=30L)
stopifnot(nrow(ids)==90, !anyDuplicated(ids$stream_index))
M <- if(mode=="replay") 128L else 5000L
B1 <- switch(mode, replay=96L, probe=32L, production=1000L)
workers <- if(mode=="production") 90L else if(mode=="probe") 1L else 8L
if(mode=="probe") ids <- ids[1,,drop=FALSE]
elapsed <- function() unname(proc.time()["elapsed"])

# Replay data and bank construction in the original preparation RNG kinds.
# The previous runner generated the inner bank in the parent R session and
# called the observed package fit in the mapper's L'Ecuyer-CMRG session.
prepare <- function(key) {
  root <- streams[[key$stream_index]]
  assign(".Random.seed",root,envir=.GlobalEnv)
  n <- config$n
  st <- sample.int(4,n,replace=TRUE,prob=unlist(config$stratum_probabilities))
  A <- rbinom(n,1,config$treatment_probability)
  rate <- config$baseline_hazard * exp(A*unlist(config$designs[[key$design]]$beta)[st])
  te <- rexp(n,rate); tc <- rexp(n,config$censoring_hazard)
  tau <- config$administrative_followup
  dat <- data.frame(id=seq_len(n),A=A,time=pmin(te,tc,tau),
    event=as.integer(te<=tc & te<=tau),x1=as.integer(st %in% c(2,4)),
    x2=as.integer(st %in% c(3,4)),stratum=st)
  outer <- parallel::nextRNGSubStream(root)
  assign(".Random.seed",outer,envir=.GlobalEnv)
  star <- matrix(rnorm(n*B1),n,B1)
  assign(".Random.seed",parallel::nextRNGSubStream(outer),envir=.GlobalEnv)
  seed <- sample.int(2000000000L,1L)
  RNGkind("Mersenne-Twister")
  set.seed(seed)
  inner <- getFromNamespace(".fs_mr_multipliers","forestsearch")(n,M,"gaussian")
  RNGkind("L'Ecuyer-CMRG")
  list(data=dat,candidates=list(g1=which(dat$x1==1),g2=which(dat$x2==1)),
    star=star,inner=inner,seed=seed)
}
spec <- list(outcome_type="survival",effect_measure="HR",treat.name="A",
             outcome.name="time", event.name="event",offset.name=NULL,
             adjust_covariates=NULL,adverse_outcome=TRUE)

infer <- function(d) {
  t0 <- elapsed()
  fit <- mr_exp_mr_calibration_fit(d$data,d$candidates,spec)
  h <- which.max(fit$beta_sub)
  t1 <- elapsed()
  obs <- mr_exp_mr_calibration_observed(fit,d$candidates[[h]],M,d$seed)
  t2 <- elapsed()
  f <- mr_exp_mr_calibration_state_bank(fit,fit$beta_sub,fit$beta_comp,
                                         d$star,d$inner,h)
  ok <- f$status=="ok" & is.finite(f$T_sub) & is.finite(f$T_comp)
  stopifnot(sum(ok)>=20)
  probs <- c(.95,.05,.975,.025)
  q <- lapply(list(selected=f$T_sub,complement=f$T_comp),function(v)
    setNames(vapply(probs,function(p) mr_exp_mr_calibration_quantile(v[ok],p),0.),as.character(probs)))
  t3 <- elapsed()
  sim <- mr_exp_mr_calibration_simultaneous(fit,d$star)
  iv <- mr_exp_mr_calibration_interval_rows(fit,obs,q,NULL,sim)
  stopifnot(nrow(iv)==10,all(is.finite(as.matrix(iv[,c("lower_95","upper_95","lower_95_two_sided","upper_95_two_sided")]))))
  for (tar in names(q)) {
    a <- iv[iv$target==tar & iv$method=="Simultaneous",]
    b <- iv[iv$target==tar & iv$method=="MR-shifted simultaneous",]
    stopifnot(identical(a$model_se,b$model_se),identical(a$critical_value,b$critical_value))
  }
  src <- rbind(data.frame(target="selected",observed=obs$sub_ij_source,source=f$ij_sub_source),
               data.frame(target="complement",observed=obs$comp_ij_source,source=f$ij_comp_source))
  src$source[is.na(src$source)] <- "unavailable"
  list(intervals=iv,quantiles=stack(q),sources=as.data.frame(xtabs(~target+observed+source,src)),
    timing=data.frame(fit=t1-t0,observed=t2-t1,calibration=t3-t2,intervals=elapsed()-t3,
      usable=sum(ok),draws=nrow(f),winner=h,observed_seed=d$seed,
      n1=length(d$candidates[[1]]),n2=length(d$candidates[[2]]),events=sum(d$data$event)))
}
worker <- function(key) {
  start <- proc.time()
  warnings <- character()
  ans <- withCallingHandlers({
    d <- prepare(key)
    prep <- elapsed()-start[["elapsed"]]
    infer(d)
  },warning=function(w) { warnings <<- c(warnings,conditionMessage(w)); invokeRestart("muffleWarning") })
  ans$timing$prepare <- prep
  ans$timing$cpu <- sum((proc.time()-start)[1:2])
  ans$timing$warnings <- paste(warnings,collapse=" | ")
  ans$quantiles$p <- rep(c(.95,.05,.975,.025),2)
  ans
}
tasks <- split(ids,seq_len(nrow(ids)))
key <- sprintf("%s_%04d",ids$design,ids$trial_id)
start <- elapsed()
ans <- mr_exp_map_datasets(tasks,worker,workers=workers,seed=20261204L,dataset_ids=key)
map_wall <- elapsed()-start
dir.create(file.path(out,"records"),showWarnings=FALSE)
for(i in seq_along(ans)) saveRDS(ans[[i]],file.path(out,"records",paste0(key[i],".rds")))
status <- data.frame(ids,pid=sapply(ans,'[[',"pid"),status=sapply(ans,'[[',"status"),
  error=sapply(ans,'[[',"error"),elapsed=sapply(ans,'[[',"elapsed_seconds"))
write.csv(status,file.path(out,"status.csv"),row.names=FALSE)
write.csv(data.frame(mode,M,B1,workers,unique_pids=length(unique(status$pid)),map_wall),
          file.path(out,"run_config.csv"),row.names=FALSE)
for(field in c("intervals","quantiles","sources","timing")) {
  rows <- lapply(which(status$status=="ok"),function(i)
    data.frame(design=ids$design[i],trial_id=ids$trial_id[i],ans[[i]]$result[[field]]))
  write.csv(do.call(rbind,rows),file.path(out,paste0(field,".csv")),row.names=FALSE)
}
stopifnot(all(status$status=="ok"))
if(mode=="replay") {
  pre <- read.csv(file.path(prior,"results/trial_method_results.csv"))
  iv <- read.csv(file.path(out,"intervals.csv"))
  paired <- merge(iv,pre,by=c("design","trial_id","target","method"),suffixes=c("_new","_old"))
  fields <- c("estimate_naive","estimate_mr","model_se","ij_se","lower_95","upper_95",
              "lower_95_two_sided","upper_95_two_sided")
  dif <- sapply(fields,function(f) max(abs(paired[[paste0(f,"_new")]]-paired[[paste0(f,"_old")]])))
  print(dif); stopifnot(nrow(paired)==900,max(dif)<1e-10)
  write.csv(data.frame(field=names(dif),max_abs_difference=dif,rows=nrow(paired)),
            file.path(out,"replay_agreement.csv"),row.names=FALSE)
}
