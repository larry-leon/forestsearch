# Combine frozen records for one milestone. No generation, fitting or multiplier draws.
args <- commandArgs(TRUE)
run <- normalizePath(args[1]); base <- normalizePath(args[2]); n <- as.integer(args[3]); out <- args[4]
stopifnot(n %in% c(1000L,5000L,10000L))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
library(data.table);setDTthreads(1L)
history <- file.path(base,"results","clinical_records.rds")
stopifnot(identical(unname(tools::sha256sum(history)),unname(readRDS(file.path(run,"extension_sources.rds"))[
  "development_experimental/cox_six_screened_2026-12-03/results/clinical_records.rds"])))
bundles <- data.table(path=history,source="original",first=1L,last=3000L)
packed <- file.path(run,"records");if(n>1000L) dir.create(packed,showWarnings=FALSE)
if(n>1000L) for(first in seq.int(3007L,3L*n+6L,by=1500L)) {
  last <- first+1499L
  path <- file.path(packed,sprintf("streams_%05d_%05d.rds",first,last))
  if(!file.exists(path)) {
    keys <- first:last;paths <- file.path(run,"checkpoints",sprintf("%04d.rds",keys))
    stopifnot(all(file.exists(paths)))
    block <- lapply(paths,readRDS)
    stopifnot(identical(vapply(block,'[[',0L,'i'),keys))
    tmp <- tempfile(tmpdir=packed);saveRDS(block,tmp)
    stopifnot(identical(readRDS(tmp),block),file.rename(tmp,path))
  }
  bundles <- rbind(bundles,list(path,"extension",first,last))
}
bundles[,sha256:=unname(tools::sha256sum(path))]
trials <- intervals <- diagnostics <- switches <- vector("list",nrow(bundles))
for(b in seq_len(nrow(bundles))) {
  rr <- readRDS(bundles$path[b])
  ii <- vapply(rr,'[[',0L,'i');labels <- (ii-1L)%/%3L+1L; gaps <- (ii-1L)%%3L-1L
  stopifnot(identical(ii,seq.int(bundles$first[b],bundles$last[b])),
    all(vapply(rr,'[[',0,'id')==labels),all(vapply(rr,'[[',0,'k')==gaps))
  tri <- rbindlist(lapply(rr,function(r) {
    a <- r$ans
    data.table(stream=r$i,k=r$k,id=r$id,ok=r$ok,h=if(!r$ok) NA_integer_ else if(is.na(a$h)) -1L else a$h-1L,
      elapsed=r$elapsed,warnings=paste(unique(r$warnings),collapse=" | "),error=if(r$ok) "" else r$error,
      passed=if(r$ok) a$passed else NA_integer_,finite_sub=if(r$ok) sum(is.finite(a$beta[1:6])) else NA_integer_,
      finite_comp=if(r$ok) sum(is.finite(a$beta[7:12])) else NA_integer_)
  }))
  tri[,source:=bundles$source[b]];trials[[b]] <- tri
  yes <- Filter(function(r) r$ok && !is.na(r$ans$h),rr)
  intervals[[b]] <- rbindlist(lapply(yes,function(r) {
    a <- r$ans; o <- a$observed
    d <- as.data.table(a$intervals)
    d[,c("stream","k","id","h"):=list(r$i,r$k,r$id,a$h-1L)]
    rs <- a$beta[a$h];rc <- a$beta[6L+a$h]
    d[,raw:=ifelse(target=="selected",rs,rc)]
    d[,mr:=ifelse(target=="selected",o$mr_sub,o$mr_comp)]
    naive <- d[method=="Naive unadjusted"]
    error <- (naive$lower_95+naive$upper_95)/2-naive$raw
    stopifnot(all(abs(error[is.finite(error)])<1e-11))
    d
  }),fill=TRUE)
  diagnostics[[b]] <- rbindlist(lapply(yes,function(r) {
    a <- r$ans;o <- a$observed
    cbind(data.table(stream=r$i,k=r$k,id=r$id,h=a$h-1L,obs_sub=o$n_inner_sub,obs_comp=o$n_inner_comp,
      obs_ij_sub=o$ij_sub_source,obs_ij_comp=o$ij_comp_source,
      obs_sub_selection=o$bias_sub_selection,obs_sub_fixed=o$bias_sub_fixed,
      obs_comp_selection=o$bias_comp_selection,obs_comp_fixed=o$bias_comp_fixed),
      as.data.table(as.list(a$diagnostics)))
  }),fill=TRUE)
  switches[[b]] <- rbindlist(lapply(yes,function(r) {
    m <- r$ans$child_winners
    data.table(k=r$k,parent=rep(seq_len(nrow(m)),ncol(m)),child=rep(colnames(m),each=nrow(m)),count=as.numeric(m))
  }))[,.(count=sum(count)),by=.(k,parent,child)]
}
tr <- rbindlist(trials);iv <- rbindlist(intervals,fill=TRUE);dg <- rbindlist(diagnostics,fill=TRUE)
stopifnot(nrow(tr)==3L*n,all(tr[, .N, by=k]$N==n),!anyDuplicated(tr$stream),!anyDuplicated(tr[,.(k,id)]),
    !any(tr$stream %in% 3001:3006),nrow(dg)==sum(tr$ok & tr$h>=0,na.rm=TRUE),!anyDuplicated(dg$stream),
    nrow(iv)==12L*nrow(dg),!anyDuplicated(iv[,.(stream,target,method)]))
fwrite(tr,file.path(out,"trials.csv.gz"));fwrite(iv,file.path(out,"intervals.csv.gz"))
fwrite(dg,file.path(out,"trial_diagnostics.csv.gz"))
fwrite(rbindlist(switches)[,.(count=sum(count)),by=.(k,parent,child)],file.path(out,"transitions.csv"))
bundles[,file:=basename(path)]
fwrite(bundles[,.(source,first,last,file,sha256)],file.path(out,"record_manifest.csv"))
