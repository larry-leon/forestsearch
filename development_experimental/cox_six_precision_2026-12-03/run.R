# Extension orchestration only. Load exactly the frozen generator and per-trial calculation.
args <- commandArgs(TRUE)
session <- normalizePath(args[1])
run <- dirname(session)
milestone <- as.integer(args[2])
stopifnot(milestone %in% c(5000L,10000L))
study <- "development_experimental/cox_six_screened_2026-12-03"
extension <- "development_experimental/cox_six_precision_2026-12-03"
mode <- "production"
old <- readRDS(file.path(study,"provenance/production_sources.rds"))
stopifnot(identical(tools::sha256sum(names(old)),old))
pkgload::load_all(".",quiet=TRUE)
for(f in names(old)[3:6]) source(f)
source(file.path(study,"clinical.R"))
needed <- c("delta","generate","task")
for(expr in parse(file.path(study,"run.R"))) {
  if(is.call(expr) && identical(expr[[1]],as.name("<-")) &&
     is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% needed) eval(expr)
}
stopifnot(all(vapply(needed,exists,TRUE,inherits=FALSE,envir=.GlobalEnv)))
paths <- c(names(old),file.path(study,c("configuration.json","results/clinical_records.rds",
  "provenance/production_sources.rds")),file.path(extension,c("run.R","run_stage.sh")))
sig <- tools::sha256sum(paths)
stamp <- file.path(run,"extension_sources.rds")
if(file.exists(stamp)) stopifnot(identical(sig,readRDS(stamp))) else {
  tmp <- tempfile(tmpdir=run);saveRDS(sig,tmp);stopifnot(file.rename(tmp,stamp))
}
writeLines(paste(sig,names(sig)),file.path(session,"source_sha256.txt"))
streams <- mr_exp_make_rng_streams(30006L,12120361L)
old_streams <- mr_exp_make_rng_streams(3006L,12120361L)
stopifnot(identical(streams[1:3006],old_streams),
          identical(streams[[3007]],parallel::nextRNGStream(old_streams[[3006]])),
          !anyDuplicated(do.call(rbind,streams),MARGIN=1))
workers <- as.integer(Sys.getenv("SIX_WORKERS","76"))
stopifnot(workers>=1L,workers<=76L)
cpdir <- file.path(run,"checkpoints")
dir.create(cpdir,showWarnings=FALSE)
cp_path <- function(i) file.path(cpdir,sprintf("%04d.rds",i))
valid <- function(i) {
  r <- tryCatch(readRDS(cp_path(i)),error=function(e) NULL)
  if(is.null(r) || !identical(r$i,i) || !isTRUE(r$id==(i-1)%/%3+1) ||
     !isTRUE(r$k==(i-1)%%3-1) || !identical(length(r$ok),1L) || is.na(r$ok)) return(FALSE)
  if(!r$ok) return(is.character(r$error) && length(r$error)==1L)
  a <- r$ans
  length(a$beta)==12L && identical(dim(a$V),c(12L,12L)) && length(a$h)==1L &&
    (is.na(a$h) || (a$h %in% 1:6 && is.data.frame(a$intervals) && nrow(a$intervals)==12L))
}
if(milestone==5000L && !file.exists(file.path(run,"stream_replay_passed.txt"))) {
  # Replay one historical stream in a private checkpoint directory and compare all inferential outputs.
  replay <- file.path(session,"replay")
  dir.create(file.path(replay,"checkpoints"),recursive=TRUE)
  destination <- run;run <- replay
  ans <- mr_exp_map_datasets(list(1L),task,workers=1L,seed_streams=streams[1])
  run <- destination
  replayed <- readRDS(file.path(replay,"checkpoints","0001.rds"))
  historical <- readRDS(file.path(study,"results/clinical_records.rds"))[[1]]
  fields <- setdiff(names(historical),"elapsed")
  stopifnot(ans[[1]]$status=="ok",identical(replayed[fields],historical[fields]))
  writeLines(c("PASS. Original 3,006 stream states preserved; 30,006 distinct states.",
               "PASS. Historical trial 1 and every inference field replay identically; excluded from extension totals."),
             file.path(run,"stream_replay_passed.txt"))
}
first <- if(milestone==5000L) 3007L else 15007L
last <- 3L*milestone+6L
if(milestone==10000L) stopifnot(file.exists(file.path(run,"milestone_5000","VALIDATED")))
ids <- seq.int(first,last)
dir.create(file.path(run,"dispatch"),showWarnings=FALSE)
dir.create(file.path(run,"quarantine"),showWarnings=FALSE)
for(lower in seq(first,last,by=1500L)) {
  block <- seq.int(lower,min(last,lower+1499L))
  existing <- block[file.exists(cp_path(block))]
  corrupt <- existing[!vapply(existing,valid,TRUE)]
  for(i in corrupt) {
    dest <- tempfile(pattern=paste0(i,"-"),tmpdir=file.path(run,"quarantine"))
    stopifnot(file.rename(cp_path(i),dest))
    cat(format(Sys.time()),"quarantined invalid checkpoint",i,dest,"\n",file=file.path(run,"retry.log"),append=TRUE)
  }
  pending <- block[!file.exists(cp_path(block))]
  if(!length(pending)) next
  dispatched <- list.files(file.path(run,"dispatch"),pattern=paste0("^",lower,"-"),full.names=TRUE)
  history <- as.integer(unlist(lapply(dispatched,scan,what=integer(),quiet=TRUE)))
  counts <- tabulate(match(history,block),nbins=length(block))
  counts <- counts[match(pending,block)]
  stopifnot(all(counts<2L))
  if(any(counts>0L)) cat(format(Sys.time()),"same-stream redispatch",paste(pending[counts>0L],collapse=","),
                           "\n",file=file.path(run,"retry.log"),append=TRUE)
  writeLines(as.character(pending),tempfile(pattern=paste0(lower,"-"),tmpdir=file.path(run,"dispatch")))
  cat(format(Sys.time()),"dispatch",length(pending),"indices",min(pending),max(pending),"\n")
  out <- mr_exp_map_datasets(as.list(pending),task,workers=min(workers,length(pending)),seed_streams=streams[pending],dataset_ids=pending)
  stopifnot(all(vapply(out,function(x)x$status=="ok",TRUE)),all(vapply(block,valid,TRUE)))
  cat(format(Sys.time()),"verified block",lower,max(block),"\n")
}
stopifnot(all(file.exists(cp_path(ids))))
