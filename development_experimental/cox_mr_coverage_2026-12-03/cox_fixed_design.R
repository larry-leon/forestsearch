mr_exp_cox_trial <- function(design, root, config, M, B1) {
  assign(".Random.seed",root,envir=.GlobalEnv)
  n <- config$n
  st <- sample.int(4,n,replace=TRUE,prob=unlist(config$stratum_probabilities))
  A <- rbinom(n,1,config$treatment_probability)
  rate <- config$baseline_hazard * exp(A*unlist(config$designs[[design]]$beta)[st])
  te <- rexp(n,rate); tc <- rexp(n,config$censoring_hazard)
  tau <- config$administrative_followup
  dat <- data.frame(id=seq_len(n),A=A,time=pmin(te,tc,tau),
    event=as.integer(te<=tc & te<=tau),x1=as.integer(st %in% c(2,4)),
    x2=as.integer(st %in% c(3,4)),stratum=st)
  outer <- parallel::nextRNGSubStream(root)
  assign(".Random.seed",outer,envir=.GlobalEnv)
  star <- matrix(rnorm(n*B1),n,B1)
  assign(".Random.seed",parallel::nextRNGSubStream(outer),envir=.GlobalEnv)
  seed <- sample.int(2000000000L,1L)
  RNGkind("Mersenne-Twister")
  set.seed(seed)
  inner <- getFromNamespace(".fs_mr_multipliers","forestsearch")(n,M,"gaussian")
  RNGkind("L'Ecuyer-CMRG")
  list(data=dat,candidates=list(g1=which(dat$x1==1),g2=which(dat$x2==1)),
    star=star,inner=inner,seed=seed)
}
mr_exp_cox_spec <- list(outcome_type="survival",effect_measure="HR",treat.name="A",
             outcome.name="time", event.name="event",offset.name=NULL,
             adjust_covariates=NULL,adverse_outcome=TRUE)
