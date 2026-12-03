# Called by run.sh and the existing Linux process-tree monitor.
args <- commandArgs(TRUE)
session <- normalizePath(args[1]); run <- normalizePath(file.path(session,"../.."))
dev <- "development_experimental"
study <- file.path(dev,"cox_mr_unequal_2026-12-03")
pkgload::load_all(".",quiet=TRUE)
src <- file.path(dev,"mr_exp",c("mr_exp_parallel.R","mr_exp_mr_calibration.R",
                                   "mr_exp_blocked_calibration.R","mr_exp_analyze.R"))
for(f in src) source(f)
generator <- file.path(dev,"cox_mr_coverage_2026-12-03","cox_fixed_design.R")
source(generator)
cfg <- jsonlite::fromJSON(file.path(study,"configuration.json"),simplifyVector=FALSE)
protect <- c(src,generator,file.path(study,c("configuration.json","run.R")),
             file.path(dev,"cox_mr_high_precision_2026-12-03/monitor.py"))
hashes <- tools::sha256sum(protect)
identity <- file.path(run,"source_hashes.rds")
if(file.exists(identity)) stopifnot(identical(readRDS(identity),hashes)) else {
  saveRDS(hashes,identity)
  writeLines(system2("git",c("rev-parse","HEAD"),stdout=TRUE),file.path(run,"baseline.txt"))
}
dir.create(file.path(run,"checkpoints"),showWarnings=FALSE)
D <- names(cfg$designs)
grid <- expand.grid(design=D,trial=seq_len(cfg$replicates_per_design),stringsAsFactors=FALSE)
grid$stream <- cfg$stream_offset+seq_len(nrow(grid))
streams <- mr_exp_make_rng_streams(max(grid$stream),cfg$seed)
grid$key <- sprintf("%s_%04d",grid$design,grid$trial)
paths <- file.path(run,"checkpoints",paste0(grid$key,".rds"))
atomic <- function(x,path) {
  tmp <- tempfile(".pending-",tmpdir=dirname(path))
  on.exit(unlink(tmp))
  saveRDS(x,tmp,version=3,compress=FALSE)
  stopifnot(file.rename(tmp,path))
}
worker <- function(i) {
  started <- proc.time(); w <- character()
  record <- tryCatch(withCallingHandlers({
    dat <- mr_exp_cox_trial(grid$design[i],streams[[grid$stream[i]]],cfg,cfg$resampling$M,cfg$resampling$B1)
    analysis <- mr_exp_analyze(dat$data[,c("id","A","time","event","x1","x2")],
      dat$candidates,mr_exp_cox_spec,star=dat$star,inner=dat$inner,seed=dat$seed,
      M=cfg$resampling$M,B1=cfg$resampling$B1,record_selection=TRUE)
    list(status="ok",error="",result=analysis,seed_observed=dat$seed,
         events=sum(dat$data$event),sizes=lengths(dat$candidates),overlap=length(intersect(dat$candidates[[1]],dat$candidates[[2]])))
  },warning=function(e){w <<- c(w,conditionMessage(e));invokeRestart("muffleWarning")}),
  error=function(e)list(status="error",error=conditionMessage(e)))
  duration <- proc.time()-started
  record <- c(as.list(grid[i,]),record,list(warnings=w,elapsed=unname(duration[3]),cpu=sum(duration[1:2]),
    pid=Sys.getpid(),session=basename(session)))
  atomic(record,paths[i])
  record$status
}
pending <- which(!file.exists(paths))
if(length(pending)) {
  # No statistical work in the controller; every trial has its own fixed stream.
  mapped <- mr_exp_map_datasets(as.list(pending),worker,workers=min(cfg$mapper_workers,length(pending)),
                                seed_streams=streams[grid$stream[pending]],dataset_ids=grid$key[pending])
  fail <- vapply(mapped,function(z) z$status!="ok",logical(1))
  if(any(fail)) write.csv(do.call(rbind,lapply(mapped[fail],as.data.frame)),file.path(session,"worker_errors.csv"),row.names=FALSE)
}
stopifnot(all(file.exists(paths)))
cat("All 5000 attempted datasets checkpointed.\n")
