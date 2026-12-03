# Usage from forestsearch root: Rscript validate.R FIXTURE_DIR OUTPUT_DIR
args <- commandArgs(TRUE); stopifnot(length(args)==2)
out <- args[2]
# Reuse the exact fixture objects from the separately executed supplied replay.
fixture <- args[1]
pkgload::load_all(".",quiet=TRUE)
source("development_experimental/mr_exp/mr_exp_mr_calibration.R")
source(Sys.getenv("MR_BLOCK_SOURCE","development_experimental/mr_exp/mr_exp_blocked_calibration.R"))
readmat <- function(s) as.matrix(read.csv(file.path(fixture,paste0("fixture_",s,".csv")),header=FALSE))
psi <- readmat("psi"); beta <- as.numeric(readmat("beta")); xi <- readmat("xi"); star <- readmat("outer")
direct <- readmat("direct"); se <- sqrt(colSums(psi^2))
fit <- list(Psi=psi,B_sub=psi[,1:2],B_comp=psi[,3:4],beta_sub=beta[1:2],beta_comp=beta[3:4],
  se_sub=se[1:2],se_comp=se[3:4],labels=c("g1","g2"),candidates=list(which(psi[,1]!=0),which(psi[,2]!=0)),log_scale=FALSE)
old <- mr_exp_mr_calibration_state_bank(fit,fit$beta_sub,fit$beta_comp,star,xi,which.max(fit$beta_sub))
new <- mr_exp_calibration_bank(fit,star,xi)
stopifnot(identical(old$selected_index,new$selected_index))
tests <- list()
compare <- function(test,a,b,limit=1e-9) {
  stopifnot(length(a)==length(b),identical(is.na(as.numeric(a)),is.na(as.numeric(b))))
  err <- if(all(is.na(a))) 0 else max(abs(a-b),na.rm=TRUE)
  tests[[length(tests)+1L]] <<- data.frame(test,n=length(a),max_abs=err,tolerance=limit)
  stopifnot(err<limit)
}
for(t in 1:2) {
 tar <- c("sub","comp")[t]; x <- direct[seq(t,nrow(direct),2),]
 for(nm in grep(paste0("(^|_)",tar,"(_|$)"),names(new),value=TRUE)) {
   if(is.character(new[[nm]])) stopifnot(identical(new[[nm]],old[[nm]]))
   else compare(nm,new[[nm]],old[[nm]])
 }
 h <- new$selected_index; id <- h+(t-1)*2
 compare(paste(tar,"ordinary fixture"),(new[[paste0("mr_",tar)]]-beta[id])/se[id],x[,11])
 compare(paste(tar,"IJ fixture"),new[[paste0("T_",tar)]],x[,10])
}
# Masked three-candidate stress case. Apply the same gate and explicit masks
# in a scalar state reconstruction for both reporting targets.
psi3 <- cbind(psi[,1:2],psi[,1]+.2*psi[,2],psi[,3:4],psi[,3]-.1*psi[,4])
fit3 <- list(Psi=psi3,beta_sub=c(0,.05,-.1),beta_comp=c(.1,0,-.2))
select <- function(x) {
 h <- max.col(t(x),ties.method="first"); h[x[cbind(h,seq_along(h))]<0] <- NA_integer_; h
}
v <- mr_exp_calibration_bank(fit3,star,xi,select=select,block=7)
child <- sweep(crossprod(psi3,star),1,c(fit3$beta_sub,fit3$beta_comp),"+")
h <- select(child[1:3,]); stopifnot(identical(h,v$selected_index),anyNA(h))
D <- crossprod(psi3,xi)
scalar <- getFromNamespace(".fs_mr_ij_var","forestsearch")
for(j in which(!is.na(h))) {
 inner <- select(sweep(D[1:3,],1,child[1:3,j],"+")); ok <- which(!is.na(inner))
 for(t in 1:2) {
  offset <- (t-1L)*3L; tar <- c("sub","comp")[t]
  ds <- D[cbind(inner+offset,seq_along(inner))]; df <- D[h[j]+offset,]
  b1 <- mean(ds[ok]); b2 <- mean(df[ok])
  zz <- scalar(xi,b1+b2-ds-df,ok)
  compare(paste("masked 3-candidate",tar,"raw"),v[[paste0("ij_",tar,"_raw")]][j],zz$tilde_V)
  compare(paste("masked 3-candidate",tar,"corrected"),v[[paste0("ij_",tar,"_corrected")]][j],zz$hat_V)
  compare(paste("masked 3-candidate",tar,"MR"),v[[paste0("mr_",tar)]][j],child[h[j]+offset,j]-b1-b2)
  stopifnot(v[[paste0("n_inner_",tar)]][j]==length(ok))
 }
}
stopifnot(length(unique(na.omit(v$n_inner_sub)))>1)
# Target-specific nonzero residual means, empty and singleton masks, and fallback sources.
r <- cbind(2+D[1,], D[2,]-1, rep(0,ncol(xi)), rep(NA_real_,ncol(xi)), D[3,])
r[seq(1,nrow(r),3),1] <- NA; r[seq(2,nrow(r),5),2] <- NA
r[-1,5] <- NA
z <- mr_exp_block_ij(xi,r,seq_len(ncol(r)))
for(j in seq_len(ncol(r))) {
 sc <- scalar(xi,r[,j],which(is.finite(r[,j])))
 compare("masked original second moment",z$corrected[j],sc$hat_V)
 src <- getFromNamespace(".fs_mr_se_from_ij","forestsearch")(sc,j)
 stopifnot(identical(z$source[j],src$source))
}
# Fit four target coordinates by native Cox robust and GLM HC3 sandwich.
set.seed(1203)
N <- 350; dat <- data.frame(A=rbinom(N,1,.5),x=rnorm(N),z=rnorm(N))
dat$time <- rexp(N,exp(.2*dat$A)); dat$event <- rbinom(N,1,.8)
dat$Y <- rbinom(N,1,plogis(-.3+.3*dat$A+.2*dat$x))
cand <- list(g1=which(dat$x>0),g2=which(dat$z<.5))
robust <- list()
for(kind in c("Cox","GLM")) {
 spec <- if(kind=="Cox") list(outcome_type="survival",effect_measure="HR",treat.name="A",outcome.name="time",event.name="event",adverse_outcome=TRUE) else list(outcome_type="binary",effect_measure="OR",treat.name="A",outcome.name="Y",adverse_outcome=TRUE)
 f <- mr_exp_mr_calibration_fit(dat,cand,spec)
 for(k in 1:4) {
  ix <- if(k<=2) cand[[k]] else setdiff(seq_len(N),cand[[k-2]])
  sub <- dat[ix,]
  model <- if(kind=="Cox") survival::coxph(survival::Surv(time,event)~A,data=sub,robust=TRUE,ties="efron",init=0) else glm(Y~A,data=sub,family=binomial())
  native <- if(kind=="Cox") vcov(model)["A","A"] else sandwich::vcovHC(model,type="HC3")["A","A"]
  val <- sum(f$Psi[,k]^2); compare(paste(kind,"native robust variance"),val,unname(native))
  robust[[length(robust)+1]] <- data.frame(kind,coordinate=k,n=length(ix),robust_variance=native,influence_variance=val,absolute_difference=abs(val-native))
 }
}
write.csv(do.call(rbind,tests),file.path(out,"fixture_checks.csv"),row.names=FALSE)
write.csv(do.call(rbind,robust),file.path(out,"robust_fit_checks.csv"),row.names=FALSE)
