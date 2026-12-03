# Five distinct validation streams reserved after the 5,000 production streams.
pkgload::load_all(".",quiet=TRUE)
dev <- "development_experimental"
study <- file.path(dev,"cox_mr_unequal_2026-12-03")
for(f in c("mr_exp_parallel","mr_exp_mr_calibration","mr_exp_blocked_calibration","mr_exp_analyze"))
  source(file.path(dev,"mr_exp",paste0(f,".R")))
source(file.path(dev,"cox_mr_coverage_2026-12-03","cox_fixed_design.R"))
cfg <- jsonlite::fromJSON(file.path(study,"configuration.json"),simplifyVector=FALSE)
streams <- mr_exp_make_rng_streams(8605,cfg$seed)
for(i in seq_along(cfg$designs)) {
  id <- names(cfg$designs)[i]
  dat <- mr_exp_cox_trial(id,streams[[8600+i]],cfg,256,64)
  input <- list(data=dat$data[,c("A","time","event","x1","x2")],candidates=dat$candidates,
                spec=mr_exp_cox_spec,star=dat$star,inner=dat$inner,M=256,B1=64,seed=dat$seed)
  old <- do.call(mr_exp_analyze,input)
  new <- do.call(mr_exp_analyze,c(input,list(record_selection=TRUE)))
  x <- new$second_layer; new$second_layer <- NULL
  fit <- mr_exp_mr_calibration_fit(input$data,dat$candidates,mr_exp_cox_spec)
  h <- which.max(fit$beta_sub); V <- fit$covariance; p <- fit$Psi[,1]-fit$Psi[,2]
  gap <- as.vector(fit$beta_sub[1]-fit$beta_sub[2]+crossprod(p,dat$star))
  inc <- as.vector(crossprod(p,dat$inner))
  parent <- ifelse(gap>=0,1L,2L)
  check <- matrix(0,2,3)
  for(j in seq_along(gap)) check[parent[j],1:2] <- check[parent[j],1:2]+
     tabulate(ifelse(gap[j]+inc>=0,1L,2L),nbins=2)
  stopifnot(identical(old,new),all(is.finite(as.matrix(old$intervals[,3:6]))),
    all(check==x$transitions),x$usable_selected==64*256,x$usable_complement==64*256,
    abs(sum(p^2)-(V[1,1]+V[2,2]-2*V[1,2]))<1e-12)
  cat(sprintf("%s stream %d sizes %d/%d, overlap %d, winner %d, finite rows %d; paired results identical; all %d inner identities accounted for.\n",
    id,8600+i,length(dat$candidates[[1]]),length(dat$candidates[[2]]),
    length(intersect(dat$candidates[[1]],dat$candidates[[2]])),h,nrow(new$intervals),sum(check)))
}
