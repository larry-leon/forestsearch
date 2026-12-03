# Run from the forestsearch root via the previous pilot's monitor.py.
args <- commandArgs(TRUE)
out <- args[1]; mode <- match.arg(args[2], c("original","blocked","ordinary","smoke"))
dir.create(file.path(out,"states"),recursive=TRUE,showWarnings=FALSE)
root <- "development_experimental"
high <- file.path(root,"cox_mr_high_precision_2026-12-03")
prior <- file.path(root,"cox_mr_calibration_2026-12-03")
pkgload::load_all(".",quiet=TRUE)
source(file.path(root,"mr_exp/mr_exp_parallel.R"))
source(file.path(root,"mr_exp/mr_exp_mr_calibration.R"))
if (mode!="original") {
  source(Sys.getenv("MR_BLOCK_SOURCE", file.path(root,"mr_exp/mr_exp_blocked_calibration.R")))
}
# Import only the saved data-and-bank preparation function and fit specification.
for (e in parse(file.path(high,"run_pilot.R"))) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]])[1] %in% c("prepare","spec")) eval(e)
}
config <- jsonlite::fromJSON(file.path(prior,"campaign_config.json"),simplifyVector=FALSE)
streams <- readRDS(file.path(prior,"raw_run/rng_streams.rds"))
ids <- subset(read.csv(file.path(prior,"rng_seed_map.csv")),trial_id<=30)
M <- 5000L; B1 <- 1000L
if(mode=="smoke") { ids <- ids[1,,drop=FALSE]; M <- 128L; B1 <- 96L }
now <- function() unname(proc.time()[3])
probs <- c(.95,.05,.975,.025)
quant <- function(a,b) lapply(list(selected=a,complement=b),function(v) {
  setNames(vapply(probs,function(p) mr_exp_mr_calibration_quantile(v,p),0.),as.character(probs))
})
analyze <- function(d) {
  t0 <- now()
  fit <- mr_exp_mr_calibration_fit(d$data,d$candidates,spec)
  h <- which.max(fit$beta_sub)
  ord <- sqrt(colSums(fit$Psi^2))
  se_diff <- max(abs(ord-c(fit$se_sub,fit$se_comp)))
  stopifnot(se_diff < 1e-12)
  t1 <- now()
  if(mode=="ordinary") {
    # Observed bank uses the mapper's RNG kind, as in fs_mr_inference().
    set.seed(d$seed)
    xi <- getFromNamespace(".fs_mr_multipliers","forestsearch")(nrow(d$data),M,"gaussian")
    zero <- mr_exp_calibration_bank(fit,matrix(0,nrow(d$data),1),xi,ij=FALSE)
    mr <- c(zero$mr_sub,zero$mr_comp)
  } else {
    obs <- mr_exp_mr_calibration_observed(fit,d$candidates[[h]],M,d$seed)
    mr <- c(obs$sub_mr,obs$comp_mr)
  }
  t2 <- now()
  if(mode=="original") {
    states <- mr_exp_mr_calibration_state_bank(fit,fit$beta_sub,fit$beta_comp,d$star,d$inner,h)
  } else {
    states <- mr_exp_calibration_bank(fit,d$star,d$inner,ij=mode!="ordinary")
  }
  if(mode!="ordinary") q <- quant(states$T_sub,states$T_comp)
  t3 <- now()
  if(mode!="original") {
    ordq <- mr_exp_ordinary_quantiles(fit,states)
  }
  t4 <- now()
  if(mode!="ordinary") {
    sim <- mr_exp_mr_calibration_simultaneous(fit,d$star)
    iv <- mr_exp_mr_calibration_interval_rows(fit,obs,q,NULL,sim)
    iv$method[iv$method=="Nested MR calibrated IJ"] <- if(mode=="original") "Original calibrated IJ" else "Blocked calibrated IJ"
  }
  if(mode!="original") oi <- mr_exp_ordinary_limits(fit,h,mr,ordq)
  t5 <- now()
  list(states=states,intervals=if(mode!="ordinary") iv,ordinary=if(mode!="original") oi,
       q=if(mode!="ordinary") q,ordq=if(mode!="original") ordq,
       observed=if(mode!="ordinary") obs,mr=mr,timing=data.frame(fit=t1-t0,observed=t2-t1,
       calibration=t3-t2,ordinary_increment=t4-t3,endpoints=t5-t4, winner=h,
       reselect=sum(states$selected_index!=h),states=nrow(states),scale_error=se_diff))
}
worker <- function(key) {
  t <- now(); cpu <- proc.time(); warn <- character()
  ans <- withCallingHandlers({
    d <- prepare(key); t1 <- now(); analyze(d)
  },warning=function(w){ warn <<- c(warn,conditionMessage(w)); invokeRestart("muffleWarning") })
  ans$timing$prep <- t1-t
  ans$timing$elapsed <- now()-t
  ans$timing$cpu <- sum((proc.time()-cpu)[1:2])
  ans$timing$warnings <- paste(warn,collapse=" | ")
  label <- sprintf("%s_%04d",key$design,key$trial_id)
  tmp <- tempfile(tmpdir=file.path(out,"states"))
  saveRDS(ans,tmp,compress=FALSE)
  stopifnot(file.rename(tmp,file.path(out,"states",paste0(label,".rds"))))
  ans$timing
}
tasks <- split(ids,seq_len(nrow(ids)))
start <- now()
z <- mr_exp_map_datasets(tasks,worker,workers=nrow(ids),seed=20261204L)
wall <- now()-start
status <- data.frame(ids,status=sapply(z,'[[','status'),error=sapply(z,'[[','error'),
                     pid=sapply(z,'[[','pid'),worker_elapsed=sapply(z,'[[','elapsed_seconds'))
write.csv(status,file.path(out,"status.csv"),row.names=FALSE)
ok <- which(status$status=="ok")
if(length(ok)) write.csv(cbind(ids[ok,],do.call(rbind,lapply(z[ok],'[[','result'))),file.path(out,"timing.csv"),row.names=FALSE)
write.csv(data.frame(mode,workers=nrow(ids),M,B1,map_seconds=wall),file.path(out,"configuration.csv"),row.names=FALSE)
stopifnot(length(ok)==nrow(ids))
