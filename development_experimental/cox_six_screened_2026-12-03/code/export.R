# Post-inference export only. Reuses checkpoints; no Cox fits.
args <- commandArgs(TRUE); root <- args[1]; out <- args[2]
library(data.table);setDTthreads(1)
dir.create(out,showWarnings=FALSE,recursive=TRUE)
paths <- file.path(root,"checkpoints",sprintf("%04d.rds",1:3000))
if(all(file.exists(paths))) {
  rec <- lapply(paths,readRDS)
  saveRDS(rec,file.path(out,"clinical_records.rds"))
} else rec <- readRDS(file.path(out,"clinical_records.rds"))
stopifnot(length(rec)==3000L,identical(as.integer(vapply(rec,'[[',0,'i')),1:3000))
tr <- rbindlist(lapply(rec,function(r){
  a <- r$ans
  data.table(k=r$k,id=r$id,ok=r$ok,error=if(r$ok) "" else r$error,
    warnings=paste(unique(r$warnings),collapse=" | "),elapsed=r$elapsed,
    h=if(!r$ok) NA_integer_ else if(is.na(a$h)) -1L else a$h-1L,
    passed=if(r$ok) a$passed else NA_integer_,finite_sub=if(r$ok) sum(is.finite(a$beta[1:6])) else NA_integer_,
    finite_comp=if(r$ok) sum(is.finite(a$beta[7:12])) else NA_integer_)
}))
fwrite(tr,file.path(out,"clinical_trials.csv"))
yes <- Filter(function(r) r$ok&&!is.na(r$ans$h),rec)
intervals <- rbindlist(lapply(yes,function(r) {
 a<-r$ans; h<-a$h; d<-as.data.table(a$intervals); o<-a$observed
 d[,c("k","id","h"):=list(r$k,r$id,h-1)]
 raw_selected <- a$beta[a$h]; raw_complement <- a$beta[6L+a$h]
 d[,raw:=ifelse(target=="selected",raw_selected,raw_complement)]
 naive <- d[method=="Naive unadjusted"]
 stopifnot(max(abs((naive$lower_95+naive$upper_95)/2-naive$raw))<1e-11)
 d[,mr:=ifelse(target=="selected",o$mr_sub,o$mr_comp)]
 d
}))
fwrite(intervals,file.path(out,"clinical_intervals.csv.gz"))
diags<-rbindlist(lapply(yes,function(r){
 a<-r$ans;o<-a$observed
 cbind(data.table(k=r$k,id=r$id,h=a$h-1L,obs_sub=o$n_inner_sub,obs_comp=o$n_inner_comp,
          obs_ij_sub=o$ij_sub_source,obs_ij_comp=o$ij_comp_source,
          obs_sub_selection=o$bias_sub_selection,obs_sub_fixed=o$bias_sub_fixed,
          obs_comp_selection=o$bias_comp_selection,obs_comp_fixed=o$bias_comp_fixed),
       as.data.table(as.list(a$diagnostics)))
}))
fwrite(diags,file.path(out,"clinical_diagnostics.csv.gz"))
transitions <- rbindlist(lapply(yes,function(r){
 m<-r$ans$child_winners
 data.table(k=r$k,id=r$id,parent=rep(1:6,ncol(m)),child=rep(colnames(m),each=nrow(m)),count=as.vector(m))
}))
fwrite(transitions,file.path(out,"clinical_transitions.csv.gz"))
