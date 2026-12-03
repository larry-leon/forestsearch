# Post-inference evaluation only. Run from the forestsearch root.
args <- commandArgs(TRUE)
stopifnot(length(args)==2)
library(data.table)
setDTthreads(1)
run <- normalizePath(args[1])
out <- args[2]
full <- file.path(out,"full")
dir.create(full,recursive=TRUE,showWarnings=FALSE)
dev <- "development_experimental"
study <- file.path(dev,"cox_mr_unequal_2026-12-03")
cfg <- jsonlite::fromJSON(file.path(study,"configuration.json"),simplifyVector=FALSE)
truth <- fread(file.path(study,"population_targets.csv"))
D <- names(cfg$designs); methods <- unlist(cfg$methods,use.names=FALSE)
grid <- CJ(design=D,trial=seq_len(cfg$replicates_per_design))
grid[,key:=sprintf("%s_%04d",design,trial)]
files <- file.path(run,"checkpoints",paste0(grid$key,".rds"))
packed <- file.path(run,"..","results","full","inference_records.rds")
if(all(file.exists(files))) {
  records <- lapply(files,readRDS)
} else if(file.exists(packed)) {
  records <- readRDS(packed)
} else stop("Expected a complete checkpoint directory or the packaged inference records")
stopifnot(length(files)==length(D)*cfg$replicates_per_design,length(records)==length(files))
stopifnot(identical(grid$key,vapply(records,'[[',"","key")))
stopifnot(setequal(vapply(records,function(r) as.integer(r$stream),1L),cfg$stream_offset+seq_along(files)))
# This compact object holds the native double-precision clinical outputs and
# trial provenance. Population truth has not been attached.
saveRDS(records,file.path(full,"inference_records.rds"),compress="gzip")
dump_csv <- function(x,name,dir=out) fwrite(x,file.path(dir,paste0(name,".csv")),na="NA")
dump_csv(truth,"population_targets")
trial <- rbindlist(lapply(records,function(r) list(design=r$design,trial=r$trial,key=r$key,
    stream=r$stream,status=r$status,error=r$error,warnings=paste(r$warnings,collapse=" | "),
    pid=r$pid,session=r$session,elapsed=r$elapsed,cpu=r$cpu)))
dump_csv(trial,"trials",full)
ok <- records[trial$status=="ok"]
get_diag <- function(r) {
  a <- r$result; o <- a$observed; h <- a$winner
  z <- lapply(c("selected","complement"),function(tar) {
    s <- if(tar=="selected") "sub" else "comp"
    coord <- if(tar=="selected") h else 2L+h
    src <- a$ij_sources[[tar]]
    qo <- a$critical$ordinary[[tar]]; qi <- a$critical$ij[[tar]]
    list(design=r$design,trial=r$trial,target=tar,winner=h,n1=r$sizes[[1]],n2=r$sizes[[2]],
      overlap=r$overlap,events=r$events,observed_seed=r$seed_observed,
      beta_hat=unname(a$coefficients[coord]),beta_mr=o[[paste0(s,"_mr")]],
      bias_selection=o[[paste0(s,"_selection_bias")]],bias_fixed=o[[paste0(s,"_fixed_bias")]],
      ordinary_se=unname(a$ordinary_scales[coord]),ij_se=o[[paste0(s,"_ij_se")]],
      observed_source=o[[paste0(s,"_ij_source")]],M=a$M,B1=a$B1,returned=a$returned,
      first_g1=a$selection_counts[[1]],first_g2=a$selection_counts[[2]],
      reselected=a$returned-a$selection_counts[h],corrected=unname(src["ij"]),raw=unname(src["ij_raw"]),
      wald=unname(src["wald_fallback"]),unavailable=unname(src["unavailable"]),
      qord95=qo[[1]],qord05=qo[[2]],qord975=qo[[3]],qord025=qo[[4]],
      qij95=qi[[1]],qij05=qi[[2]],qij975=qi[[3]],qij025=qi[[4]],
      sim_lower=a$critical$simultaneous$lower_critical,
      sim_upper=a$critical$simultaneous$upper_critical,sim_two=a$critical$simultaneous$two_sided_critical)
  })
  rbindlist(z)
}
diag <- rbindlist(lapply(ok,get_diag))
stopifnot(max(abs(diag$beta_hat-diag$bias_selection-diag$bias_fixed-diag$beta_mr))<1e-10,
          all(diag$corrected+diag$raw+diag$wald+diag$unavailable==diag$B1))
dump_csv(diag,"trial_diagnostics",full)
transitions <- rbindlist(lapply(ok,function(r) {
 x <- r$result$second_layer
 mat <- x$transitions
 data.table(design=r$design,trial=r$trial,parent=rep(seq_len(nrow(mat)),ncol(mat)),
   child=rep(colnames(mat),each=nrow(mat)),draws=as.numeric(mat),
   skipped_parent=x$skipped_parents,usable_sub=x$usable_selected,usable_comp=x$usable_complement)
}))
dump_csv(transitions,"second_layer_by_trial",full)
second <- transitions[,.(child1=sum(draws[child=="1"]),child2=sum(draws[child=="2"]),
 none=sum(draws[child=="none"]),changed=sum(draws[child!=as.character(parent) & child!="none"]),
 usable_sub=usable_sub[1],usable_comp=usable_comp[1],skipped=skipped_parent[1]),by=.(design,trial)]
second[,total:=child1+child2+none]
stopifnot(all(second$total==(cfg$resampling$B1-second$skipped)*cfg$resampling$M))
mc_pair <- function(x) sd(x)/sqrt(length(x))
dump_csv(second[,.(inner_attempts=sum(total),skipped_outer=sum(skipped),inner_none=sum(none),
 usable_selected=sum(usable_sub),usable_complement=sum(usable_comp),
 p_g1=mean(child1/total),mcse_g1=mc_pair(child1/total),
 p_switch=mean(changed/total),mcse_switch=mc_pair(changed/total)),by=design],"inner_reselection")
dump_csv(diag[target=="selected",.(n1=mean(n1),n2=mean(n2),overlap=mean(overlap),
 events=mean(events),mcse_n1=mc_pair(n1),mcse_n2=mc_pair(n2),mcse_overlap=mc_pair(overlap)),by=design],"membership")
covs <- rbindlist(lapply(ok,function(r) {
  a <- r$result; C <- a$covariance
  stopifnot(isTRUE(all.equal(unname(diag(C)),unname(a$ordinary_scales^2),tolerance=1e-12)))
  data.table(design=r$design,trial=r$trial,row=rep(rownames(C),ncol(C)),
             col=rep(colnames(C),each=nrow(C)),covariance=as.numeric(C))
}))
dump_csv(covs,"fitted_covariances",full)
iv <- rbindlist(lapply(ok,function(r) cbind(design=r$design,trial=r$trial,r$result$intervals)))
stopifnot(nrow(iv)==12L*length(ok),setequal(unique(iv$method),methods),!anyDuplicated(iv[,.(design,trial,target,method)]))
iv <- merge(iv,diag[,.(design,trial,target,winner,beta_hat,beta_mr,ordinary_se,ij_se)],by=c("design","trial","target"))
# Score after inference against the population working coefficient of each
# trial's winner or its induced complement.
iv <- merge(iv,truth,by="design")
iv[,beta:=fifelse(target=="selected",fifelse(winner==1,beta_g1,beta_g2),
                  fifelse(winner==1,beta_g1_complement,beta_g2_complement))]
iv[, (setdiff(names(truth),"design")):=NULL]
iv[, `:=`(bias_unadjusted=beta_hat-beta,bias_mr=beta_mr-beta,
 width=upper_95_two_sided-lower_95_two_sided,cover_lower=lower_95<=beta,cover_upper=upper_95>=beta,
 lower_two_error=lower_95_two_sided>beta,upper_two_error=upper_95_two_sided<beta)]
iv[,cover_two:=!lower_two_error & !upper_two_error]
for(suffix in c("","_two_sided")) for(center in c("beta_hat","beta_mr")) {
 iv[, (paste0("lower_distance_",center,suffix)):=get(center)-get(paste0("lower_95",suffix))]
 iv[, (paste0("upper_distance_",center,suffix)):=get(paste0("upper_95",suffix))-get(center)]
}
dump_csv(iv,"trial_intervals",full)
mcse <- function(x) { x<-x[is.finite(x)]; sd(x)/sqrt(length(x)) }
events <- c("cover_lower","cover_upper","cover_two","lower_two_error","upper_two_error")
measures <- c("beta_hat","beta_mr","bias_unadjusted","bias_mr","lower_95","upper_95",
              "lower_95_two_sided","upper_95_two_sided","width",grep("_distance_",names(iv),value=TRUE))
# A method/endpoint has its own available-case denominator if any limit fails.
coverage <- melt(iv,id.vars=c("design","target","method"),measure.vars=events,
                 variable.name="endpoint",variable.factor=FALSE)
coverage <- coverage[,.(attempted=cfg$replicates_per_design,available=sum(!is.na(value)),
                       count=sum(value,na.rm=TRUE)),by=.(design,target,method,endpoint)]
coverage[,rate:=count/available][,mcse:=sqrt(rate*(1-rate)/available)]
dump_csv(coverage,"coverage")
est <- melt(iv,id.vars=c("design","target","method"),measure.vars=measures,variable.name="quantity",variable.factor=FALSE)
est <- est[,.(available=sum(is.finite(value)),mean=mean(value,na.rm=TRUE),mcse=mcse(value)),by=.(design,target,method,quantity)]
dump_csv(est,"estimates")
# A shift in the simultaneous centre must translate every endpoint by that exact amount.
sim <- iv[method=="Simultaneous"]; shift <- iv[method=="MR-shifted simultaneous"]
setkeyv(sim,c("design","trial","target")); setkeyv(shift,c("design","trial","target"))
stopifnot(identical(sim[,.(design,trial,target)],shift[,.(design,trial,target)]))
for (lim in c("lower_95","upper_95","lower_95_two_sided","upper_95_two_sided")) {
  stopifnot(max(abs(shift[[lim]]-sim[[lim]]-(sim$beta_mr-sim$beta_hat)),na.rm=TRUE)<1e-12)
}
cal <- iv[method %in% c("Ordinary robust-SE MR","Blocked calibrated IJ")]
a <- cal[method=="Ordinary robust-SE MR"]; b <- cal[method=="Blocked calibrated IJ"]
setkeyv(a,c("design","trial","target")); setkeyv(b,c("design","trial","target"))
stopifnot(identical(a[,.(design,trial,target)],b[,.(design,trial,target)]))
diffs <- lapply(c(events,"lower_95","upper_95","lower_95_two_sided","upper_95_two_sided","width"),function(k){
 delta <- as.numeric(a[[k]])-as.numeric(b[[k]])
 data.table(design=a$design,target=a$target,quantity=k,difference=delta)[,.(paired=sum(is.finite(difference)),
   ordinary_minus_ij=mean(difference,na.rm=TRUE),paired_mcse=mcse(difference),
   ordinary_only=if(k %in% events) sum(difference==1,na.rm=TRUE) else NA_integer_,
   ij_only=if(k %in% events) sum(difference== -1,na.rm=TRUE) else NA_integer_),
   by=.(design,target,quantity)]
})
dump_csv(rbindlist(diffs),"paired")
selection <- diag[,.(analyzed=.N,g1=sum(winner==1),g2=sum(winner==2),
 p_g1=mean(winner==1),mcse_g1=mcse(winner==1),perturbed=sum(B1),
 first_returned=sum(returned),first_g1=sum(first_g1),first_g2=sum(first_g2),
 p_first_g1=mean(first_g1/B1),mcse_first_g1=mcse(first_g1/B1),
 reselected=sum(reselected),p_reselected=mean(reselected/B1),mcse_reselected=mcse(reselected/B1),
 observed_corrected=sum(observed_source=="ij"),observed_raw=sum(observed_source=="ij_raw"),
 observed_wald=sum(observed_source=="wald_fallback"),child_corrected=sum(corrected),child_raw=sum(raw),
 child_wald=sum(wald),child_unavailable=sum(unavailable)),by=.(design,target)]
dump_csv(selection,"selection_and_sources")
attempts <- trial[,.(attempted=.N,successful=sum(status=="ok"),failed=sum(status!="ok"),
                      warnings=sum(nzchar(warnings)),mean_seconds=mean(elapsed),median_seconds=median(elapsed),
                      max_seconds=max(elapsed)),by=design]
dump_csv(attempts,"attempts")
# Independently verify principal endpoints' paired count identities.
for(k in c("cover_lower","cover_upper")) {
 p <- rbindlist(diffs)[quantity==k]
 for(i in seq_len(nrow(p))) {
   v <- coverage[design==p$design[i] & target==p$target[i] & endpoint==k]
   stopifnot(v[method=="Ordinary robust-SE MR",count]-v[method=="Blocked calibrated IJ",count]==
             p$ordinary_only[i]-p$ij_only[i])
 }
}
sessions <- list.dirs(file.path(run,"sessions"),recursive=FALSE)
runtime <- rbindlist(lapply(sessions,function(dir) {
 sums <- jsonlite::fromJSON(file.path(dir,"process_totals.json"))
 sm <- fread(file.path(dir,"resource_samples.csv")); host <- jsonlite::fromJSON(file.path(dir,"resources.json"))
 error_file <- file.path(dir,"worker_errors.csv")
 data.table(session=basename(dir),worker_errors=if(file.exists(error_file)) nrow(fread(error_file)) else 0L,
   peak_processes=max(sm$processes),wall=sums$wall,cpu=sums$cpu_user+sums$cpu_system,
   mean_busy_cpus=(sums$cpu_user+sums$cpu_system)/sums$wall,exit=sums$exit,
   workers=length(unique(trial[session==basename(dir),pid])),
   sampled_peak_pss_GiB=max(sm$sum_pss)/2^30,sampled_peak_rss_GiB=max(sm$sum_rss)/2^30,
   physical=host$physical,logical=host$logical,affinity=length(host$affinity),
   available_at_launch_GiB=host$mem_available/2^30,max_sample_gap=max(diff(sm$elapsed)),
   dataset_mean=mean(trial$elapsed),dataset_median=median(trial$elapsed),dataset_max=max(trial$elapsed))
}))
dump_csv(runtime,"runtime")
stopifnot(sum(attempts$attempted)==length(D)*cfg$replicates_per_design,sum(attempts$successful)==length(ok))
writeLines(c(sprintf("Independent trials: %d",length(records)),
  sprintf("Distinct dataset streams: %d",uniqueN(trial$stream)),
  sprintf("Completed observed-data fits: %d",length(ok)),
  sprintf("Method by target interval rows: %d",nrow(iv)),
  sprintf("Finite one-sided lower and upper endpoints: %d, %d",sum(is.finite(iv$lower_95)),sum(is.finite(iv$upper_95))),
  sprintf("Finite two-sided intervals: %d",sum(is.finite(iv$lower_95_two_sided)&is.finite(iv$upper_95_two_sided))),
  "Each fitted covariance diagonal agrees with squared ordinary scales.",
  "Both observed MR terms reconstruct the reported MR point estimates.",
  "Simultaneous endpoint translations agree with the MR change of centre.",
  "Paired calibration coverage differences agree with the discordant counts.",
  "Every calibration state accounted for in variance-source totals."),
 file.path(out,"verification.txt"))
writeLines(readLines(file.path(run,"baseline.txt")),file.path(out,"baseline.txt"))
