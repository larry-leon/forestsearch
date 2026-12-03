#!/usr/bin/env Rscript
# Reproducible, checkpointed Cox diagnostic for five MR confidence methods.
# DGM truth is attached only after the observed-data inference worker returns.

options(stringsAsFactors = FALSE)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", TZ = "UTC")
argv <- commandArgs(trailingOnly = TRUE)
opts <- list(output = NULL, replicates = 100L, workers = 2L,
             b1 = 96L, b2 = 64L, m = 128L, sensitivity = TRUE)
for (a in argv) {
  z <- strsplit(sub("^--", "", a), "=", fixed = TRUE)[[1L]]
  if (length(z) == 2L) opts[[z[[1L]]]] <- z[[2L]]
}
if (is.null(opts$output) || !nzchar(opts$output))
  stop("provide --output=/path/to/output", call. = FALSE)
output_dir <- normalizePath(opts$output, mustWork = FALSE)
opts$replicates <- as.integer(opts$replicates)
opts$workers <- as.integer(opts$workers)
opts$b1 <- as.integer(opts$b1); opts$b2 <- as.integer(opts$b2); opts$m <- as.integer(opts$m)
opts$sensitivity <- tolower(as.character(opts$sensitivity)) %in% c("true", "1", "yes")
if (opts$replicates < 1L || opts$workers < 1L || opts$b1 < 20L ||
    opts$b2 < 2L || opts$m < 2L) stop("invalid run dimensions", call. = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
checkpoint_dir <- file.path(output_dir, "checkpoints")
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
script_arg <- grep("^--file=", commandArgs(), value=TRUE)
script_path <- normalizePath(sub("^--file=", "", script_arg[[1L]]))
repo_root <- Sys.getenv("FORESTSEARCH_ROOT", unset=normalizePath(file.path(dirname(script_path), "..", "..")))
if (!dir.exists(file.path(repo_root, "R"))) stop("could not locate forestsearch source root", call.=FALSE)
if (!requireNamespace("pkgload", quietly = TRUE)) stop("pkgload is required")
pkgload::load_all(repo_root, quiet = TRUE)
source(file.path(repo_root, "development_experimental/mr_exp/mr_exp_parallel.R"))
source(file.path(repo_root, "development_experimental/mr_exp/mr_exp_mr_calibration.R"))

base_config <- list(
  study = "fixed two-candidate Cox, no screening; three effect-gap designs",
  n = 500L, replicates_per_design = opts$replicates,
  designs = list(
    tie = list(beta = c(.20,.20,.20,.20)),
    close = list(beta = c(.15,.20,.18,.23)),
    separated = list(beta = c(-.10,.80,-.35,.40))),
  stratum_order = c("00","10","01","11"),
  stratum_probabilities = c(.30,.20,.20,.30),
  treatment_probability = .5, baseline_hazard = .04,
  censoring_hazard = .025, administrative_followup = 8,
  candidates = list(g1 = "x1=1", g2 = "x2=1"),
  analysis = list(outcome_type="survival", effect_measure="HR",
    treatment="A", outcome="time", event="event", adjustment=NULL,
    cox_ties="Efron (coxph default)", cox_timefix=TRUE,
    selection="maxeff", screening="none", complement="induced by winning subgroup"),
  methods = c("Simultaneous", "MR-shifted simultaneous",
    "Original normal MR-IJ", "Calibrated IJ", "Iterated calibrated IJ"),
  resampling = list(first_level=opts$b1, conditional_second_level=opts$b2,
    observed_and_perturbed_MR_IJ=opts$m, multiplier="Gaussian",
    shared_subject_multipliers=TRUE),
  seed = 20261203L, mapper_workers=opts$workers,
  finite_bank_sensitivity=opts$sensitivity,
  fidelity = "Inference uses only each observed simulated dataset, fixed candidate memberships, the model specification, fitted influence contributions and explicit Gaussian multipliers. DGM values are attached after inference only for operating-characteristic scoring.")
config_path <- file.path(output_dir, "campaign_config.json")
config_json <- as.character(jsonlite::toJSON(base_config, auto_unbox = TRUE, pretty = TRUE, digits = 15))
if (file.exists(config_path)) {
  old <- readLines(config_path, warn = FALSE)
  if (!identical(paste(old, collapse="\n"), config_json))
    stop("campaign_config.json differs from requested run; use a fresh output directory", call. = FALSE)
} else writeLines(config_json, config_path)

with_seed <- function(seed, code) {
  had <- exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
  if (had) old <- get(".Random.seed", envir=.GlobalEnv)
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had) assign(".Random.seed", old, envir=.GlobalEnv)
    else if (exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)) rm(".Random.seed", envir=.GlobalEnv)
  }, add=TRUE)
  set.seed(as.integer(seed)); force(code)
}
with_stream <- function(stream, code) {
  had <- exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
  if (had) old <- get(".Random.seed", envir=.GlobalEnv)
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had) assign(".Random.seed", old, envir=.GlobalEnv)
    else if (exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)) rm(".Random.seed", envir=.GlobalEnv)
  }, add=TRUE)
  RNGkind("L'Ecuyer-CMRG"); assign(".Random.seed", stream, envir=.GlobalEnv); force(code)
}
streams_after <- function(root, count) {
  out <- vector("list", count); out[[1L]] <- root
  if (count > 1L) for (i in 2:count) out[[i]] <- parallel::nextRNGSubStream(out[[i-1L]])
  out
}

# Population Cox working targets: roots of the expected partial-likelihood
# score under the fixed DGM and independent right-censoring. This function is
# used only after inference for scoring; no output enters the inference worker.
stratum <- 1:4
x1_str <- c(0,1,0,1); x2_str <- c(0,0,1,1)
p_str <- unlist(base_config$stratum_probabilities)
cox_population_target <- function(beta_stratum, stratum_keep) {
  d <- expand.grid(j=1:4, a=0:1)
  d <- d[d$j %in% stratum_keep, , drop=FALSE]
  lambda_event <- base_config$baseline_hazard * exp(d$a * beta_stratum[d$j])
  score <- function(theta) {
    f <- function(tt) vapply(tt, function(t) {
      risk <- p_str[d$j] * base_config$treatment_probability *
        exp(-(lambda_event + base_config$censoring_hazard) * t)
      w <- risk * exp(theta * d$a)
      abar <- sum(w*d$a)/sum(w)
      sum(risk * lambda_event * (d$a - abar))
    }, numeric(1))
    stats::integrate(f, 0, base_config$administrative_followup,
      rel.tol=1e-9, subdivisions=200L)$value
  }
  stats::uniroot(score, c(-5,5), tol=1e-11)$root
}
strata_sets <- list(g1=c(2L,4L), g2=c(3L,4L), g1c=c(1L,3L), g2c=c(1L,2L))
truth_by_design <- lapply(base_config$designs, function(d) {
  setNames(vapply(strata_sets, function(j) cox_population_target(d$beta,j), numeric(1)), names(strata_sets))
})
truth_table <- do.call(rbind, lapply(names(truth_by_design), function(d) {
  z <- truth_by_design[[d]]
  data.frame(design=d, beta_g1=z[["g1"]], beta_g2=z[["g2"]],
    beta_g1_complement=z[["g1c"]], beta_g2_complement=z[["g2c"]],
    candidate_gap_g1_minus_g2=z[["g1"]]-z[["g2"]], stringsAsFactors=FALSE)
}))
write.csv(truth_table, file.path(output_dir,"population_cox_targets.csv"), row.names=FALSE)

fit_warning_diagnostic <- function(data, index, label) {
  dd <- data[index, , drop=FALSE]
  warning_text <- character()
  fit <- withCallingHandlers(
    tryCatch(survival::coxph(survival::Surv(time,event) ~ A, data=dd,
      robust=FALSE, model=FALSE, x=FALSE, y=FALSE, init=0),
      error=function(e) structure(list(message=conditionMessage(e)), class="cox_fit_error")),
    warning=function(w) { warning_text <<- c(warning_text, conditionMessage(w)); invokeRestart("muffleWarning") })
  if (inherits(fit,"cox_fit_error")) return(data.frame(fit=label,n=length(index),events=sum(dd$event),status="error",beta=NA_real_,sigma_dfbeta=NA_real_,warning_count=length(warning_text),warnings=paste(unique(warning_text),collapse=" | "),error=fit$message))
  cf <- stats::coef(fit); db <- tryCatch(stats::residuals(fit,type="dfbeta"),error=function(e) NULL)
  sigma <- if (is.null(db)) NA_real_ else sqrt(sum(as.numeric(db)^2))
  ok <- length(cf)>0 && is.finite(unname(cf[["A"]])) && is.finite(sigma) && sigma>0
  data.frame(fit=label,n=length(index),events=sum(dd$event),status=if(ok) if(length(warning_text)) "ok_with_warning" else "ok" else "unusable",beta=if(length(cf)&&is.finite(unname(cf[["A"]]))) unname(cf[["A"]]) else NA_real_,sigma_dfbeta=sigma,warning_count=length(warning_text),warnings=paste(unique(warning_text),collapse=" | "),error="")
}

make_trial <- function(design_name, trial_id, root_stream, n, b1, b2, m) {
  ss <- streams_after(root_stream, 5L)
  beta <- base_config$designs[[design_name]]$beta
  dat <- with_stream(ss[[1L]], {
    st <- sample.int(4L,n,replace=TRUE,prob=p_str)
    xx1 <- as.integer(st %in% c(2L,4L)); xx2 <- as.integer(st %in% c(3L,4L))
    A <- stats::rbinom(n,1L,base_config$treatment_probability)
    rate <- base_config$baseline_hazard * exp(A*beta[st])
    te <- stats::rexp(n,rate=rate); tc <- stats::rexp(n,rate=base_config$censoring_hazard)
    tau <- base_config$administrative_followup
    data.frame(id=seq_len(n),A=A,time=pmin(te,tc,tau),event=as.integer(te<=tc & te<=tau),x1=xx1,x2=xx2,stratum=st)
  })
  candidates <- list(g1=which(dat$x1==1L),g2=which(dat$x2==1L))
  spec <- list(outcome_type="survival",effect_measure="HR",treat.name="A",outcome.name="time",event.name="event",offset.name=NULL,adjust_covariates=NULL,adverse_outcome=TRUE)
  xi_star <- with_stream(ss[[2L]], matrix(stats::rnorm(n*b1),n,b1))
  seed_obs <- with_stream(ss[[3L]], sample.int(2000000000L,1L))
  xi_mr <- with_seed(seed_obs,utils::getFromNamespace(".fs_mr_multipliers","forestsearch")(n,m,"gaussian"))
  xi_cond <- with_stream(ss[[4L]],matrix(stats::rnorm(n*b2),n,b2))
  xi_mr_cond <- with_stream(ss[[5L]],matrix(stats::rnorm(n*m),n,m))
  fit_diag <- do.call(rbind,lapply(names(candidates),function(k) fit_warning_diagnostic(dat,candidates[[k]],k)))
  comp_diag <- do.call(rbind,lapply(names(candidates),function(k) fit_warning_diagnostic(dat,setdiff(seq_len(n),candidates[[k]]),paste0(k,"^c"))))
  fit_diag <- rbind(fit_diag,comp_diag)
  list(task=list(data=dat,candidates=candidates,spec=spec,
      selected_members=NULL,xi_star=xi_star,xi_mr_star=xi_mr,
      xi_cond=xi_cond,xi_mr_cond=xi_mr_cond,draws_observed=m,
      seed_observed=seed_obs),
    meta=list(design=design_name,trial_id=as.integer(trial_id),n=n,
      stream_index=NA_integer_,seed_observed=seed_obs,
      candidate_n1=length(candidates$g1),candidate_n2=length(candidates$g2),
      overlap_n=length(intersect(candidates$g1,candidates$g2)),events=sum(dat$event),
      fit_diagnostics=fit_diag))
}

worker <- function(t) {
  fit <- mr_exp_mr_calibration_fit(t$data,t$candidates,t$spec)
  selected_members <- t$candidates[[which.max(fit$beta_sub)]]
  mr_exp_mr_calibrate_dataset(data=t$data,candidates=t$candidates,spec=t$spec,
    selected_members=selected_members,xi_star=t$xi_star,xi_mr_star=t$xi_mr_star,
    xi_cond=t$xi_cond,xi_mr_cond=t$xi_mr_cond,
    draws_observed=t$draws_observed,seed_observed=t$seed_observed)
}

atomic_save_rds <- function(object,path) {
  tmp <- paste0(path,".tmp.",Sys.getpid()); saveRDS(object,tmp,version=3)
  if (!file.rename(tmp,path)) stop("atomic rename failed for ",path,call.=FALSE)
}
write_status <- function(status,done,planned,elapsed,detail="") {
  x <- data.frame(status=status,completed=done,planned=planned,elapsed_seconds=elapsed,detail=detail,updated_utc=format(Sys.time(),tz="UTC",usetz=TRUE))
  write.csv(x,file.path(output_dir,"run_status.csv"),row.names=FALSE)
}

planned <- 3L*opts$replicates
master_streams <- mr_exp_make_rng_streams(planned,base_config$seed)
atomic_save_rds(master_streams,file.path(output_dir,"rng_streams.rds"))
seed_rows <- list(); tasks_to_run <- list(); metas_to_run <- list()
for (di in seq_along(names(base_config$designs))) {
  dn <- names(base_config$designs)[[di]]
  for (id in seq_len(opts$replicates)) {
    si <- (di-1L)*opts$replicates+id
    ck <- file.path(checkpoint_dir,sprintf("%s_%04d.rds",dn,id))
    seed_rows[[length(seed_rows)+1L]] <- data.frame(design=dn,trial_id=id,
      stream_index=si,base_seed=base_config$seed,checkpoint=basename(ck))
    if (file.exists(ck)) next
    x <- make_trial(dn,id,master_streams[[si]],base_config$n,opts$b1,opts$b2,opts$m)
    x$meta$stream_index <- si
    key <- sprintf("%s_%04d",dn,id)
    tasks_to_run[[key]] <- x$task; metas_to_run[[key]] <- x$meta
  }
}
seed_map <- do.call(rbind,seed_rows)
write.csv(seed_map,file.path(output_dir,"rng_seed_map.csv"),row.names=FALSE)

read_checkpoints <- function() {
  ff <- list.files(checkpoint_dir,pattern="^[a-z]+_[0-9]{4}\\.rds$",full.names=TRUE)
  if (!length(ff)) return(list())
  lapply(ff,readRDS)
}
write_aggregates <- function() {
  recs <- read_checkpoints()
  if (!length(recs)) return(invisible(NULL))
  trial_diag <- do.call(rbind,lapply(recs,function(r) {
    z <- r$fit_diagnostics
    data.frame(design=r$design,trial_id=r$trial_id,status=r$status,error=r$error,
      elapsed_seconds=r$elapsed_seconds,n=r$n,events=r$events,candidate_n1=r$candidate_n1,
      candidate_n2=r$candidate_n2,overlap_n=r$overlap_n,
      observed_selected=if(r$status=="ok") r$result$observed$selected_index else NA_integer_,
      observed_sub_ij_source=if(r$status=="ok") r$result$observed$sub_ij_source else NA_character_,
      observed_comp_ij_source=if(r$status=="ok") r$result$observed$comp_ij_source else NA_character_,
      f1_total=if(r$status=="ok") r$result$diagnostics$n_f1 else NA_integer_,
      f1_usable=if(r$status=="ok") r$result$diagnostics$n_f1_usable else NA_integer_,
      f2_conditional=if(r$status=="ok") r$result$diagnostics$n_f2_conditional else NA_integer_,
      f2_usable_selected=if(r$status=="ok") r$result$diagnostics$n_f2_usable_selected else NA_integer_,
      f2_usable_complement=if(r$status=="ok") r$result$diagnostics$n_f2_usable_complement else NA_integer_,
      first_level_reselection=if(r$status=="ok") r$result$diagnostics$selected_reselection_rate else NA_real_,
      mean_conditional_reselection=if(r$status=="ok") r$result$diagnostics$mean_conditional_reselection else NA_real_,
      stringsAsFactors=FALSE)
  }))
  write.csv(trial_diag,file.path(output_dir,"trial_diagnostics.csv"),row.names=FALSE)
  fits <- do.call(rbind,lapply(recs,function(r) {z<-r$fit_diagnostics; z$design<-r$design; z$trial_id<-r$trial_id; z}))
  write.csv(fits,file.path(output_dir,"cox_fit_diagnostics.csv"),row.names=FALSE)
  rows <- list()
  for (r in recs) if (r$status=="ok") {
    iv <- r$result$intervals
    H <- r$result$observed$selected_index
    for (j in seq_len(nrow(iv))) {
      tar <- iv$target[[j]]
      g <- if (tar=="selected") if (H==1L) "g1" else "g2" else if (H==1L) "g1c" else "g2c"
      truth <- truth_by_design[[r$design]][[g]]
      rows[[length(rows)+1L]] <- data.frame(design=r$design,trial_id=r$trial_id,
        selected_index=H,selected_label=if(H==1L) "g1" else "g2",target=tar,
        method=iv$method[[j]],truth_log_hr=truth,
        estimate_naive=iv$estimate_naive[[j]],estimate_mr=iv$estimate_mr[[j]],
        naive_bias=iv$estimate_naive[[j]]-truth,mr_bias=iv$estimate_mr[[j]]-truth,
        lower_95=iv$lower_95[[j]],upper_95=iv$upper_95[[j]],
        lower_95_two_sided=iv$lower_95_two_sided[[j]],upper_95_two_sided=iv$upper_95_two_sided[[j]],
        lower_covered=iv$lower_95[[j]]<=truth,upper_covered=iv$upper_95[[j]]>=truth,
        two_sided_covered=iv$lower_95_two_sided[[j]]<=truth && iv$upper_95_two_sided[[j]]>=truth,
        width_two_sided=iv$width_95_two_sided[[j]],
        lower_distance_from_mr=iv$lower_distance_from_mr[[j]],
        upper_distance_from_mr=iv$upper_distance_from_mr[[j]],
        model_se=iv$model_se[[j]],ij_se=iv$ij_se[[j]],critical_value=iv$critical_value[[j]],
        stringsAsFactors=FALSE)
    }
  }
  interval_records <- if(length(rows)) do.call(rbind,rows) else data.frame()
  if(nrow(interval_records)) write.csv(interval_records,file.path(output_dir,"trial_method_results.csv"),row.names=FALSE)
  if(nrow(interval_records)) {
    groups <- split(interval_records,list(interval_records$design,interval_records$target,interval_records$method),drop=TRUE)
    summary_rows <- lapply(groups,function(d) {
      n <- nrow(d); pl <- mean(d$lower_covered); pu <- mean(d$upper_covered); p2 <- mean(d$two_sided_covered)
      data.frame(design=d$design[[1]],target=d$target[[1]],method=d$method[[1]],
        attempted=opts$replicates,interval_available=n,
        lower_covered=sum(d$lower_covered),lower_coverage=pl,lower_mcse=sqrt(pl*(1-pl)/n),
        upper_covered=sum(d$upper_covered),upper_coverage=pu,upper_mcse=sqrt(pu*(1-pu)/n),
        two_sided_covered=sum(d$two_sided_covered),two_sided_coverage=p2,two_sided_mcse=sqrt(p2*(1-p2)/n),
        mean_naive_bias=mean(d$naive_bias),se_naive_bias=stats::sd(d$naive_bias)/sqrt(n),
        mean_mr_bias=mean(d$mr_bias),se_mr_bias=stats::sd(d$mr_bias)/sqrt(n),
        mean_lower=mean(d$lower_95),mean_upper=mean(d$upper_95),
        mean_width_two_sided=mean(d$width_two_sided),
        mean_lower_distance_from_mr=mean(d$lower_distance_from_mr),
        mean_upper_distance_from_mr=mean(d$upper_distance_from_mr),
        stringsAsFactors=FALSE)
    })
    summary_tab <- do.call(rbind,summary_rows)
    write.csv(summary_tab,file.path(output_dir,"summary_by_design_target_method.csv"),row.names=FALSE)
    comparisons <- list(); method_names <- unique(interval_records$method)
    for (des in unique(interval_records$design)) for (tar in unique(interval_records$target)) {
      dd <- interval_records[interval_records$design==des & interval_records$target==tar,]
      for (ep in c("lower_covered","upper_covered","two_sided_covered")) for (a in seq_along(method_names)) for (b in seq_along(method_names)) if (a<b) {
        aa <- dd[dd$method==method_names[[a]],c("trial_id",ep)]; bb<-dd[dd$method==method_names[[b]],c("trial_id",ep)]
        m <- merge(aa,bb,by="trial_id",suffixes=c("_a","_b")); dif <- as.numeric(m[[paste0(ep,"_a")]])-as.numeric(m[[paste0(ep,"_b")]])
        comparisons[[length(comparisons)+1L]] <- data.frame(design=des,target=tar,endpoint=ep,
          method_a=method_names[[a]],method_b=method_names[[b]],n_paired=length(dif),
          coverage_difference_a_minus_b=mean(dif),paired_mcse=stats::sd(dif)/sqrt(length(dif)),stringsAsFactors=FALSE)
      }
    }
    write.csv(do.call(rbind,comparisons),file.path(output_dir,"paired_coverage_comparisons.csv"),row.names=FALSE)
  }
  failures <- trial_diag[trial_diag$status!="ok",]
  write.csv(failures,file.path(output_dir,"failed_trials.csv"),row.names=FALSE)
  invisible(NULL)
}

start_time <- Sys.time(); write_status("running",length(list.files(checkpoint_dir,pattern="^[a-z]+_[0-9]{4}\\.rds$")),planned,0,"checkpointed run; dataset map uses fixed worker count")
if (length(tasks_to_run)) {
  batch_size <- 4L
  starts <- seq(1L,length(tasks_to_run),by=batch_size)
  keys <- names(tasks_to_run)
  for (st in starts) {
    ix <- st:min(length(keys),st+batch_size-1L)
    batch <- tasks_to_run[ix]
    t0 <- proc.time()[["elapsed"]]
    mapped <- mr_exp_map_datasets(batch,worker,workers=opts$workers,
      seed=base_config$seed+1L,dataset_ids=names(batch))
    elapsed_batch <- proc.time()[["elapsed"]]-t0
    for (ii in seq_along(batch)) {
      key <- names(batch)[[ii]]; meta <- metas_to_run[[key]]; res <- mapped[[ii]]
      truth <- truth_by_design[[meta$design]]
      rec <- list(design=meta$design,trial_id=meta$trial_id,n=meta$n,
        stream_index=meta$stream_index,seed_observed=meta$seed_observed,
        candidate_n1=meta$candidate_n1,candidate_n2=meta$candidate_n2,
        overlap_n=meta$overlap_n,events=meta$events,
        fit_diagnostics=meta$fit_diagnostics,
        status=res$status,error=res$error,elapsed_seconds=res$elapsed_seconds,
        result=res$result,truth_map=truth)
      ck <- file.path(checkpoint_dir,sprintf("%s_%04d.rds",meta$design,meta$trial_id))
      atomic_save_rds(rec,ck)
    }
    done <- length(list.files(checkpoint_dir,pattern="^[a-z]+_[0-9]{4}\\.rds$"))
    elapsed <- as.numeric(difftime(Sys.time(),start_time,units="secs"))
    write_status("running",done,planned,elapsed,paste0("last batch ",length(ix)," datasets; elapsed batch sec ",round(elapsed_batch,2)))
    write_aggregates()
    cat(sprintf("CHECKPOINT %d/%d; last_batch=%d; elapsed_seconds=%.1f\n",done,planned,length(ix),elapsed),file=file.path(output_dir,"heartbeat.log"),append=TRUE)
    flush.console()
  }
}
write_aggregates()

# Same three datasets, same RNG stream prefixes, larger multiplier banks. This
# measures finite-bank sensitivity without generating additional patient trials.
if (opts$sensitivity) {
  sens_path <- file.path(output_dir,"finite_bank_sensitivity.csv")
  if (!file.exists(sens_path)) {
    sens_tasks <- list(); sens_meta <- list(); truth_d <- names(base_config$designs)
    master_streams_sens <- master_streams
    for (dn in truth_d) {
      ck <- file.path(checkpoint_dir,sprintf("%s_%04d.rds",dn,1L))
      primary <- readRDS(ck)
      di <- match(dn,truth_d); si <- (di-1L)*opts$replicates+1L
      hi <- make_trial(dn,1L,master_streams_sens[[si]],base_config$n,2L*opts$b1,2L*opts$b2,2L*opts$m)
      if (hi$meta$seed_observed != primary$seed_observed) stop("finite-bank streams did not preserve the observed seed")
      key <- paste0("sens_",dn); sens_tasks[[key]] <- hi$task; sens_meta[[key]]<-list(meta=hi$meta,primary=primary)
    }
    sens_mapped <- mr_exp_map_datasets(sens_tasks,worker,workers=min(opts$workers,2L),seed=base_config$seed+2L,dataset_ids=names(sens_tasks))
    sens_rows <- list()
    for (i in seq_along(sens_mapped)) {
      z <- sens_mapped[[i]]; m <- sens_meta[[i]]
      if(z$status!="ok") {sens_rows[[i]]<-data.frame(design=sub("^sens_","",names(sens_mapped)[[i]]),status=z$status,error=z$error);next}
      high <- z$result; pri <- m$primary$result
      for(tar in c("selected","complement")) {
        q1 <- pri$f1_quantiles[[tar]]; qh1<-high$f1_quantiles[[tar]]
        q2 <- pri$iterated_quantiles[[tar]]; qh2<-high$iterated_quantiles[[tar]]
        for (p in names(q1)) sens_rows[[length(sens_rows)+1L]]<-data.frame(
          design=m$meta$design,trial_id=1L,target=tar,probability=p,
          q_calibrated_primary=unname(q1[[p]]),q_calibrated_high=unname(qh1[[p]]),
          q_calibrated_difference=unname(qh1[[p]]-q1[[p]]),
          q_iterated_primary=unname(q2[[p]]),q_iterated_high=unname(qh2[[p]]),
          q_iterated_difference=unname(qh2[[p]]-q2[[p]]),
          mr_estimate_primary=if(tar=="selected") pri$observed$sub_mr else pri$observed$comp_mr,
          mr_estimate_high=if(tar=="selected") high$observed$sub_mr else high$observed$comp_mr,
          ij_se_primary=if(tar=="selected") pri$observed$sub_ij_se else pri$observed$comp_ij_se,
          ij_se_high=if(tar=="selected") high$observed$sub_ij_se else high$observed$comp_ij_se,
          stringsAsFactors=FALSE)
      }
    }
    write.csv(do.call(rbind,sens_rows),sens_path,row.names=FALSE)
  }
}
write_status("complete",length(list.files(checkpoint_dir,pattern="^[a-z]+_[0-9]{4}\\.rds$")),planned,as.numeric(difftime(Sys.time(),start_time,units="secs")),"completed or resumed all configured datasets; see status and failure tables")
writeLines(capture.output(sessionInfo()),file.path(output_dir,"sessionInfo.txt"))
cat("COMPLETE\n")
