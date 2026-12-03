# Run after the three benchmark maps have finished. No fitted truth enters a worker.
args <- commandArgs(TRUE)
base <- args[1]; out <- args[2]; dir.create(out,recursive=TRUE,showWarnings=FALSE)
high <- "development_experimental/cox_mr_high_precision_2026-12-03/results"
ref <- read.csv(file.path(high,"paired_trial_results.csv"))
labels <- c("original","blocked","ordinary")
get_status <- function(mode) read.csv(file.path(base,mode,"status.csv"))
statuses <- lapply(labels,get_status); names(statuses) <- labels
for (v in statuses) stopifnot(nrow(v)==90,all(v$status=="ok"),length(unique(v$pid))==90)
diffmax <- function(a,b) {stopifnot(length(a)==length(b),all(is.finite(a)),all(is.finite(b))); max(abs(a-b))}
intervals <- errors <- diag <- list()
for(i in seq_len(90)) {
  key <- statuses$original[i,c("design","trial_id")]
  fname <- sprintf("%s_%04d.rds",key$design,key$trial_id)
  z <- lapply(labels,function(k) readRDS(file.path(base,k,"states",fname)))
  names(z) <- labels
  a <- z$original; b <- z$blocked; o <- z$ordinary
  A <- a$states; B <- b$states; O <- o$states
  stopifnot(identical(A$selected_index,B$selected_index),identical(B$selected_index,O$selected_index))
  old <- subset(ref,design==key$design & trial_id==key$trial_id)
  h <- b$timing$winner
  stopifnot(nrow(old)==10,all(old$selected_index==h),a$timing$winner==h,o$timing$winner==h)
  for(target in c("selected","complement")) {
    s <- if(target=="selected") "sub" else "comp"
    j <- match(target,c("selected","complement"))
    nm <- function(x) paste("ij",s,x,sep="_")
    ai <- a$intervals[a$intervals$target==target,]
    bi <- b$intervals[b$intervals$target==target & b$intervals$method=="Blocked calibrated IJ",]
    oi <- b$ordinary[b$ordinary$target==target,]
    solo <- o$ordinary[o$ordinary$target==target,]
    truth <- unique(old$truth_log_hr[old$target==target]); stopifnot(length(truth)==1)
    ends <- c("lower_95","upper_95","lower_95_two_sided","upper_95_two_sided")
    ai$method[ai$method=="Naive unadjusted"] <- "Naive robust Wald"
    ordinary <- bi
    ordinary[,c("method",ends)] <- oi[,c("method",ends)]
    both <- rbind(ai,bi,ordinary)
    v <- data.frame(design=key$design,trial_id=key$trial_id,selected=h,target=target,
      method=both$method,beta_hat=both$estimate_naive,beta_mr=both$estimate_mr,
      ordinary_se=both$model_se,ij_se=both$ij_se,truth=truth,both[,ends])
    v$bias_unadjusted <- v$beta_hat-truth; v$bias_mr <- v$beta_mr-truth
    v$width <- v$upper_95_two_sided-v$lower_95_two_sided
    for(ctr in c("beta_hat","beta_mr")) for(side in c("lower","upper")) for(two in c("","_two_sided")) {
      loc <- v[[paste0(side,"_95",two)]]; center <- v[[ctr]]
      v[[paste0(side,"_distance_",ctr,two)]] <- if(side=="lower") center-loc else loc-center
    }
    v$cover_lower <- v$lower_95<=truth; v$cover_upper <- v$upper_95>=truth
    v$cover_two_lower <- v$lower_95_two_sided<=truth; v$cover_two_upper <- v$upper_95_two_sided>=truth
    v$cover_two <- v$cover_two_lower & v$cover_two_upper
    intervals[[length(intervals)+1L]] <- v
    ix <- match(ai$method,c("Simultaneous","MR-shifted simultaneous","Naive robust Wald","Original normal MR-IJ","Original calibrated IJ"))
    oldmethod <- c("Simultaneous","MR-shifted simultaneous","Naive unadjusted","Original normal MR-IJ","Nested MR calibrated IJ")[ix]
    oldtar <- old[old$target==target,]; oldtar <- oldtar[match(oldmethod,oldtar$method),]
    both_ij <- ai[ai$method=="Original calibrated IJ",]
    check <- c(selection_bias=diffmax(A[[paste0("bias_",s,"_selection")]],B[[paste0("bias_",s,"_selection")]]),
      fixed_bias=diffmax(A[[paste0("bias_",s,"_fixed")]],B[[paste0("bias_",s,"_fixed")]]),
      mr=diffmax(A[[paste0("mr_",s)]],B[[paste0("mr_",s)]]),
      raw=diffmax(A[[nm("raw")]],B[[nm("raw")]]),corrected=diffmax(A[[nm("corrected")]],B[[nm("corrected")]]),
      used=diffmax(A[[nm("used")]],B[[nm("used")]]),ij_scale=diffmax(A[[nm("se")]],B[[nm("se")]]),
      studentized=diffmax(A[[paste0("T_",s)]],B[[paste0("T_",s)]]),
      quantile=diffmax(a$q[[target]],b$q[[target]]),
      limit=diffmax(as.matrix(both_ij[,ends]),as.matrix(bi[,ends])),
      old_pilot_limit=diffmax(as.matrix(ai[,ends]),as.matrix(oldtar[,ends])),
      previous_ordinary_scale=diffmax(ai$model_se,oldtar$model_se),
      standalone_obs_mr=diffmax(o$mr[j],b$mr[j]),
      standalone_state_mr=diffmax(O[[paste0("mr_",s)]],B[[paste0("mr_",s)]]),
      standalone_quantile=diffmax(o$ordq[[target]],b$ordq[[target]]),
      standalone_limits=diffmax(as.matrix(solo[,ends]),as.matrix(oi[,ends])))
    stopifnot(max(check)<1e-9,identical(A[[nm("source")]],B[[nm("source")]]),
      all(A[[paste0("n_inner_",s)]]==B[[paste0("n_inner_",s)]]))
    errors[[length(errors)+1L]] <- data.frame(key,target,as.list(check))
    diag[[length(diag)+1L]] <- data.frame(key,target,winner=h,reselected=b$timing$reselect,
      draws=b$timing$states,obs_source=b$observed[[paste0(s,"_ij_source")]],
      corrected=sum(B[[nm("source")]]=="ij"),raw=sum(B[[nm("source")]]=="ij_raw"),
      wald=sum(B[[nm("source")]]=="wald_fallback"),unavailable=sum(!is.finite(B[[nm("se")]])),
      t(a$q[[target]]),t(b$ordq[[target]]),check.names=TRUE)
  }
}
save_rows <- function(x,name) write.csv(do.call(rbind,x),file.path(out,name),row.names=FALSE)
save_rows(intervals,"per_trial_intervals.csv");save_rows(errors,"conformance.csv")
dd <- do.call(rbind,diag)
names(dd)[(ncol(dd)-7):ncol(dd)] <- paste(rep(c("q_ij","q_ord"),each=4),rep(c("95","05","975","025"),2),sep="_")
write.csv(dd,file.path(out,"trial_diagnostics.csv"),row.names=FALSE)
iv <- do.call(rbind,intervals)
summ <- lapply(split(iv,list(iv$design,iv$target,iv$method),drop=TRUE),function(x) {
  info <- x[1,c("design","target","method")]
  info$attempted <- 30L; info$available <- nrow(x)
  flags <- grep("^cover_",names(x),value=TRUE)
  for(n in setdiff(names(x),c(names(info),"trial_id","selected","truth",flags))) info[[paste0("mean_",n)]] <- mean(x[[n]])
  for(n in flags) {
    p <- mean(x[[n]]); info[[paste0(n,"_n")]] <- sum(x[[n]])
    info[[n]] <- p; info[[paste0(n,"_mcse")]] <- sqrt(p*(1-p)/nrow(x))
  }
  info
})
save_rows(summ,"scenario_summary.csv")
# Binary companion retains the original doubles, including numerical residuals.
saveRDS(list(per_trial=iv,scenario=do.call(rbind,summ),conformance=do.call(rbind,errors),
             diagnostics=dd),file.path(out,"full_precision.rds"),version=3)
