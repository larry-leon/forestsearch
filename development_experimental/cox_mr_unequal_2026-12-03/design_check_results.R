# Independent-trial assessment of the planning approximation, after all fits.
# All inference outputs are already frozen. Never called by the clinical worker.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
library(data.table)
setDTthreads(1)
out <- args[1]; study <- args[2]
records <- readRDS(file.path(out,"full","inference_records.rds"))
good <- Filter(function(x) x$status=="ok",records)
gaps <- rbindlist(lapply(good,function(r) {
  a <- r$result; V <- a$covariance
  data.table(design=r$design,trial=r$trial,gap=unname(a$coefficients[1]-a$coefficients[2]),
     v1=V[1,1],v2=V[2,2],c12=V[1,2],contrast_var=V[1,1]+V[2,2]-2*V[1,2])
}))
ref <- fread(file.path(study,"design_validation.csv"))
validation <- gaps[,{
  s <- sd(gap); mu <- mean(gap); n <- .N
  list(n=n,sample_gap=mu,sample_gap_mcse=s/sqrt(n),sample_sd=s,
       sample_sd_mcse=sd((gap-mu)^2)/(2*s*sqrt(n)),root_mean_fitted_var=sqrt(mean(contrast_var)),
       mean_fitted_cov12=mean(c12))
},by=design]
validation <- merge(validation,ref[,.(design,k,true_gap=beta_g1-beta_g2,planning_sd=contrast_se)],by="design")
validation[,empirical_standardized_gap:=true_gap/sample_sd]
fwrite(validation,file.path(out,"achieved_sampling_gaps.csv"))
