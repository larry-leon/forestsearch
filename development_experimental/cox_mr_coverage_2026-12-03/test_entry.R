pkgload::load_all(".",quiet=TRUE)
d <- "development_experimental"
s <- file.path(d,"cox_mr_coverage_2026-12-03")
for(f in c("mr_exp_parallel","mr_exp_mr_calibration","mr_exp_blocked_calibration","mr_exp_analyze")) source(file.path(d,"mr_exp",paste0(f,".R")))
source(file.path(s,"cox_fixed_design.R"))
cfg <- jsonlite::fromJSON(file.path(s,"configuration.json"),simplifyVector=FALSE)
root <- mr_exp_make_rng_streams(1,cfg$seed)[[1]]
x <- mr_exp_cox_trial("tie",root,cfg,128,96)
a <- mr_exp_analyze(x$data,x$candidates,mr_exp_cox_spec,M=128,B1=96,seed=x$seed,star=x$star,inner=x$inner)
b <- mr_exp_analyze(x$data,x$candidates,mr_exp_cox_spec,"ordinary",128,96,x$seed,x$star,x$inner)
ep <- c("lower_95","upper_95","lower_95_two_sided","upper_95_two_sided")
orig <- read.csv(file.path(d,"cox_mr_calibration_2026-12-03/results/trial_method_results.csv"))
orig <- subset(orig,design=="tie" & trial_id==1)
orig$method[orig$method=="Naive unadjusted"] <- "Naive robust Wald"
orig$method[orig$method=="Nested MR calibrated IJ"] <- "Blocked calibrated IJ"
m <- merge(orig,a$intervals,by=c("method","target"),suffixes=c(".old",".new"))
delta <- max(abs(as.matrix(m[paste0(ep,".old")])-as.matrix(m[paste0(ep,".new")])))
standalone <- max(abs(as.matrix(b$intervals[ep])-as.matrix(subset(a$intervals,method=="Ordinary robust-SE MR")[ep])))
stopifnot(nrow(a$intervals)==12,nrow(m)==10,delta<1e-12,standalone<1e-12)
cat(sprintf("Observed-data API smoke, historical tie ID 1. Ten reference rows, max endpoint difference %.4g. Ordinary-only versus joint %.4g.\n",delta,standalone))
