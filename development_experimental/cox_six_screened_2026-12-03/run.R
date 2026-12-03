args <- commandArgs(TRUE)
session <- normalizePath(args[1]); run <- dirname(session); mode <- args[2]
study <- Sys.getenv("SIX_STUDY","development_experimental/cox_six_screened_2026-12-03")
pkgload::load_all(".",quiet=TRUE)
for(f in c("mr_exp_parallel","mr_exp_mr_calibration","mr_exp_blocked_calibration","mr_exp_forest_identifier"))
  source(file.path("development_experimental/mr_exp",paste0(f,".R")))
source(file.path(study,"clinical.R"))
delta <- rbind(c(.8,.21337017,.74531939,.1),c(.8,.21337017,.3,.1),c(.8,.73678881,.3,.1))
streams <- mr_exp_make_rng_streams(3006,12120361L)
generate <- function(k) {
  j <- rep(1:4,c(20,40,80,260))
  A <- unlist(lapply(c(20,40,80,260),function(n) sample(rep(0:1,each=n/2))))
  T <- rexp(400,.035*exp(A*delta[k+2,j])); C <- rexp(400,.025)
  data.frame(x1=as.integer(j<=2),x2=as.integer(j %in% c(1,3)),A,time=pmin(T,C),event=as.integer(T<=C))
}
task <- function(i) {
  k <- (i-1)%%3-1L; id <- (i-1)%/%3+1L; warnings <- character()
  start <- proc.time()[3]
  record <- tryCatch(withCallingHandlers({
    df <- generate(k)
    stream <- parallel::nextRNGSubStream(streams[[i]])
    bank <- function(n) {
      assign(".Random.seed",stream,.GlobalEnv)
      stream <<- parallel::nextRNGSubStream(stream)
      matrix(rnorm(400*n),400,n)
    }
    M <- if(mode=="test") 192L else 5000L; B <- if(mode=="test") 64L else 1000L
    obs <- bank(M); star <- bank(B); inner <- bank(M)
    ans <- six_analyze(df,obs,star,inner)
    if(mode=="test") {
      fit <- six_fit(df); ids <- six_family(df)
      raw <- mr_exp_forest_fit(df,ids,list(outcome_type="survival",effect_measure="HR",treat.name="A",
                  outcome.name="time",event.name="event",adverse_outcome=TRUE))$Psi
      typ <- interaction(df$x1,df$x2,df$A,drop=TRUE)
      independent <- Reduce("+",lapply(split(seq_len(400),typ),function(ix) length(ix)*cov(raw[ix,,drop=FALSE])))
      stopifnot(max(abs(independent-fit$covariance))<1e-12,all(lengths(ids)==c(60,100,340,300,80,260)))
      sel <- six_selector(qnorm(.95)*fit$se_sub)
      edge <- matrix(-Inf,6,2);edge[1,1] <- qnorm(.95)*fit$se_sub[1]
      stopifnot(sel(edge)[1]==1L,is.na(sel(edge)[2]))
      if(!is.na(ans$h)) {
        h <- ans$h; v <- crossprod(fit$Psi,obs); w <- sel(fit$beta_sub+v[1:6,])
        for(o in c(0L,6L)) {
          a <- v[cbind(o+w,seq_len(M))]; b <- v[o+h,]; ok <- which(is.finite(a+b))
          bias <- mean(a[ok])+mean(b[ok])
          ij <- getFromNamespace(".fs_mr_ij_var","forestsearch")(obs,bias-a-b,ok)
          se <- getFromNamespace(".fs_mr_se_from_ij","forestsearch")(ij,sqrt(independent[o+h,o+h]))$se
          nm <- if(o==0) "sub" else "comp"
          stopifnot(abs(ans$observed[[paste0("mr_",nm)]]-(ans$beta[o+h]-bias))<1e-11,
                    abs(ans$observed[[paste0("ij_",nm,"_se")]]-se)<1e-10)
        }
      }
    }
    list(ok=TRUE,ans=ans)
  },warning=function(w){warnings <<- c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),
  error=function(e) list(ok=FALSE,error=conditionMessage(e)))
  record <- c(list(i=i,k=k,id=id,elapsed=unname(proc.time()[3]-start),warnings=warnings),record)
  if(mode=="test") {if(!record$ok) stop(record$error);return(c(i=i,h=record$ans$h,seconds=record$elapsed))}
  f <- file.path(run,"checkpoints",sprintf("%04d.rds",i))
  tmp <- tempfile(tmpdir=dirname(f));saveRDS(record,tmp);stopifnot(file.rename(tmp,f))
  record$ok
}
if(mode=="test") {
  out <- mr_exp_map_datasets(as.list(3001:3006),task,workers=2L,seed_streams=streams[3001:3006])
  print(out);stopifnot(all(vapply(out,function(x)x$status=="ok",TRUE)))
} else {
  sources <- c(file.path(study,c("clinical.R","run.R")),file.path("development_experimental/mr_exp",
    paste0(c("mr_exp_parallel","mr_exp_mr_calibration","mr_exp_blocked_calibration","mr_exp_forest_identifier"),".R")))
  sig <- tools::sha256sum(sources); stamp <- file.path(run,"production_sources.rds")
  if(file.exists(stamp)) stopifnot(identical(sig,readRDS(stamp))) else saveRDS(sig,stamp)
  dir.create(file.path(run,"checkpoints"),showWarnings=FALSE)
  ids <- which(!file.exists(file.path(run,"checkpoints",sprintf("%04d.rds",1:3000))))
  if(length(ids)) {
    out <- mr_exp_map_datasets(as.list(ids),task,workers=min(76L,length(ids)),seed_streams=streams[ids])
    stopifnot(all(vapply(out,function(x)x$status=="ok",TRUE)))
  }
}
