# Estimate the finite-frame precision separately from the practical trial fit.
args <- commandArgs(TRUE)
run <- args[1]; out <- args[2]
pkgload::load_all(".",quiet=TRUE)
trial <- readRDS(file.path(run,"trial_01.rds"))
frame <- readRDS(file.path(run,"evaluation_frame.rds"))
x <- read.csv(file.path(out,"id01_observed.csv"))
stopifnot(nrow(x)==1L,!is.na(x$winner))
parse_rule <- getFromNamespace(".fs_resolve_membership","forestsearch")
one <- function(d,label) {
  ix <- parse_rule(d,x$winner)$in_region
  do.call(rbind,lapply(c("selected","complement"),function(target) {
    use <- if(target=="selected") ix else !ix
    f <- survival::coxph(survival::Surv(y_sim,event_sim)~treat_sim,data=d[use,],
                        robust=TRUE,ties="efron",control=survival::coxph.control(timefix=TRUE))
    data.frame(sample=label,target=target,n=sum(use),d0=sum(d$event_sim[use & d$treat_sim==0]),
      d1=sum(d$event_sim[use & d$treat_sim==1]),beta=unname(coef(f)),se=sqrt(vcov(f)[1,1]))
  }))
}
rows <- rbind(one(trial,"trial"),one(frame,"full_frame"),
              one(frame[seq_len(nrow(frame))%%2L==0L,],"even_rows"),
              one(frame[seq_len(nrow(frame))%%2L==1L,],"odd_rows"))
print(rows); write.csv(rows,file.path(out,"scoring_precision.csv"),row.names=FALSE)
