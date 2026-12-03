# Two diagnostic streams outside production. Run from the repository root.
root <- "development_experimental/cox_six_screened_2026-12-03"
study <- Sys.getenv("SIX_STUDY",root)
pkgload::load_all(".",quiet=TRUE)
for(f in c("mr_exp_parallel","mr_exp_mr_calibration","mr_exp_blocked_calibration","mr_exp_forest_identifier"))
  source(file.path("development_experimental/mr_exp",paste0(f,".R")))
source(file.path(study,"clinical.R"))
# The production generator is taken directly from the frozen source.
for(expr in parse(file.path(study,"run.R"))) {
  if(is.call(expr) && identical(expr[[1]],as.name("<-")) &&
     as.character(expr[[2]])[1] %in% c("generate","delta")) eval(expr)
}
streams <- mr_exp_make_rng_streams(3002L,12120361L)
worker <- function(i) {
  df <- generate((i-1L)%%3L-1L)
  seed <- parallel::nextRNGSubStream(streams[[i]])
  bank <- function(n) {
    assign(".Random.seed",seed,.GlobalEnv)
    seed <<- parallel::nextRNGSubStream(seed)
    matrix(rnorm(400*n),nrow=400)
  }
  obs <- bank(192L);star <- bank(64L);inner <- bank(192L)
  six_analyze(df,obs,star,inner)
}
ids <- 3001:3002
a <- mr_exp_map_datasets(as.list(ids),worker,workers=1L,seed_streams=streams[ids])
b <- mr_exp_map_datasets(as.list(ids),worker,workers=2L,seed_streams=streams[ids])
for(i in seq_along(ids)) stopifnot(a[[i]]$status=="ok",b[[i]]$status=="ok",
     identical(a[[i]]$result,b[[i]]$result),!is.na(a[[i]]$result$h))
s <- six_selector(rep(1,6))
x <- c(1.1,0,0,0,0,0)
stopifnot(identical(s(cbind(x,x+c(-1,2,0,0,0,0),x-2)),c(1L,2L,NA_integer_)))
cat("PASS. Two independent preflight streams produced identical complete inference records with one and two workers.\n")
cat("PASS. Exact screen admits a previously failing candidate after perturbation and permits an empty return.\n")
