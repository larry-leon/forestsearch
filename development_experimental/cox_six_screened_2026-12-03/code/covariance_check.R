# Audit screened identity and sampling/fitted covariance using saved coefficients only.
args <- commandArgs(TRUE); out <- args[1]
x <- readRDS(file.path(out,"clinical_records.rds"))
pop <- read.csv(file.path(out,"covariance.csv"))
labels <- c(paste0("g",1:6),paste0("g",1:6,"c"))
grids <- list()
for(k in -1:1) {
  trials <- Filter(function(r) r$k==k,x)
  stopifnot(length(trials)==1000L)
  for(r in trials) {
    a <- r$ans
    eligible <- a$beta[1:6]>=qnorm(.95)*sqrt(diag(a$V)[1:6])
    h <- if(any(eligible)) which.max(replace(a$beta[1:6],!eligible,-Inf)) else NA_integer_
    stopifnot(identical(as.integer(h),a$h),sum(eligible)==a$passed)
  }
  fits <- vapply(trials,function(r) as.vector(r$ans$V),double(144))
  empirical <- cov(t(vapply(trials,function(r)r$ans$beta,numeric(12))))
  grid <- expand.grid(row=labels,col=labels,stringsAsFactors=FALSE)
  keys <- paste(grid$row,grid$col); ref <- pop[pop$k==k,]
  grid$k <- k;grid$population <- ref$covariance[match(keys,paste(ref$row,ref$col))]
  grid$fitted_mean <- rowMeans(fits);grid$fitted_mcse <- apply(fits,1,sd)/sqrt(length(trials))
  grid$sampling_covariance <- as.vector(empirical)
  grids[[as.character(k)]] <- grid
}
write.csv(do.call(rbind,grids),file.path(out,"fitted_covariance_check.csv"),row.names=FALSE)
cat("PASS: all 3,000 stored winners and admission counts match the exact screen using the fitted covariance.\n")
