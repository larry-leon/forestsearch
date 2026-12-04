# Clinical integration for the fixed-grid, exhaustive maxeff/maxeffCons path.
# Inputs are the analysis rows and a specified cut grid; only baseline columns
# reach get_FSdata. Cut positions are conditional on the observed baseline data.
mr_exp_forest_family <- function(data, variables, maxk=2L, n.min=60L, minp=.025,
                                 focus=c("maxeffCons","maxeff"), jcuts=NULL,
                                 cut_args=list()) {
  focus <- match.arg(focus)
  stopifnot(is.data.frame(data),length(variables)>0L,!anyDuplicated(variables),
            all(variables %in% names(data)),all(complete.cases(data[,variables,drop=FALSE])),
            length(maxk)==1L,maxk %in% 1:3, n.min>=0, minp>=0, minp<1)
  allowed <- c("cont.cutoff","conf_force","defaultcut_names","conf.cont_medians",
               "conf.cont_medians_force","cut_type","exclude_cuts","collapse_cuts","collapse_cuts_args")
  stopifnot(all(names(cut_args) %in% allowed),length(names(cut_args))==length(cut_args))
  native <- asNamespace("forestsearch")
  df <- data[,variables,drop=FALSE]
  stopifnot(!any(c(".mr_y",".mr_e") %in% variables))
  df$.mr_y <- 0; df$.mr_e <- 1
  fs <- do.call(native$get_FSdata,c(list(df.analysis=df,confounders.name=variables,
    conf.cont_jcuts=jcuts,use_lasso=FALSE,use_grf=FALSE,outcome.name=".mr_y",
    event.name=".mr_e",details=FALSE),cut_args))
  Z <- as.matrix(native$dummy(fs$df[,fs$confs_names,drop=FALSE]))
  stopifnot(nrow(Z)==nrow(data),ncol(Z)>0L,!anyNA(Z))
  L <- ncol(Z); maxk <- min(maxk,L)
  comb <- native$generate_combination_indices(L,maxk)
  rmin <- if(focus=="maxeff") 0 else eval(formals(native$subgroup.search)$rmin)
  if(focus=="maxeff") minp <- 0
  fam <- list(); seen <- new.env(hash=TRUE,parent=emptyenv())
  ledger <- vector("list",comb$max_count)
  for(i in seq_len(comb$max_count)) {
    flags <- native$get_covs_in(i,maxk,L,comb$counts_1,comb$indices_1,
      comb$counts_2,comb$indices_2,comb$counts_3,comb$indices_3)
    x <- Z[,flags==1,drop=FALSE]
    label <- paste(colnames(x),collapse=" & ")
    ix <- unname(which(native$get_subgroup_membership(Z,flags)))
    key <- paste(ix,collapse=",")
    why <- if(!native$has_positive_variance(x)) "constant" else if(!native$meets_prevalence_threshold(x,minp)) {
      "prevalence"
    } else if(native$extract_idx_flagredundancy(x,rmin)$flag.redundant) "redundant" else if(length(ix)<=n.min) {
      "size"
    } else if(exists(key,envir=seen,inherits=FALSE)) "same_membership" else "eligible"
    if(why=="eligible") {
      fam[[label]] <- ix
      assign(key,TRUE,envir=seen)
    }
    ledger[[i]] <- data.frame(label=label,K=ncol(x),n=length(ix),status=why)
  }
  ledger <- do.call(rbind,ledger)
  # Resolve expressions against the actual cut grid of this dataset. Different
  # expressions can share membership here and disagree in the scoring population.
  terms <- setNames(native$FS_labels(colnames(Z), fs$confs), colnames(Z))
  ledger$expression <- vapply(strsplit(ledger$label," & ",fixed=TRUE),
    function(x) paste(terms[x],collapse=" & "), character(1))
  list(candidates=fam,ledger=ledger,cut_names=colnames(Z),cut_expressions=fs$confs,focus=focus)
}

# Observed minimum information is distinct from baseline preprocessing and
# from the HR/Pcons gates. Return the observed gate without imposing a replay law.
mr_exp_forest_event_counts <- function(data,candidates,treatment,event,d0.min=10L,d1.min=10L) {
  a <- data[[treatment]]
  e <- data[[event]]
  minima <- c(d0.min,d1.min)
  stopifnot(length(a)==nrow(data), length(e)==nrow(data),all(a %in% 0:1),all(e %in% 0:1),
    length(minima)==2L,all(is.finite(minima)),all(minima>=0 & minima==floor(minima)))
  d0 <- vapply(candidates,function(ix) sum(e[ix]==1 & a[ix]==0),integer(1))
  d1 <- vapply(candidates,function(ix) sum(e[ix]==1 & a[ix]==1),integer(1))
  data.frame(label=as.character(names(candidates)),d0=unname(d0),d1=unname(d1),
             event_eligible=unname(d0>=d0.min & d1>=d1.min))
}

# Assemble the two coordinates associated with each identity using the native
# influence fits. Structurally unavailable complements carry missing columns.
mr_exp_forest_fit <- function(data,candidates,spec,subject_id=rownames(data)) {
  native <- asNamespace("forestsearch")
  stopifnot(is.data.frame(data),length(candidates)>0L,!is.null(names(candidates)),
    all(nzchar(names(candidates))),!anyDuplicated(names(candidates)),
    all(vapply(candidates,function(i) is.numeric(i) && length(i)>0 && !anyNA(i) &&
      !anyDuplicated(i) && all(i==as.integer(i) & i>=1L & i<=nrow(data)),logical(1))))
  cols <- c(spec$treat.name,spec$outcome.name,spec$event.name,spec$adjust_covariates,spec$offset.name)
  stopifnot(all(cols %in% names(data)),all(complete.cases(data[,cols,drop=FALSE])))
  subject_id <- as.character(subject_id)
  stopifnot(length(subject_id)==nrow(data),!anyNA(subject_id),
            all(nzchar(subject_id)),!anyDuplicated(subject_id))
  G <- length(candidates); all_ids <- seq_len(nrow(data))
  comps <- lapply(candidates,function(i)setdiff(all_ids,i))
  members <- c(unname(candidates),unname(comps))
  # Opaque labels prevent collisions with user-provided subgroup names.
  names(members) <- paste0("coordinate",seq_along(members))
  treatment <- data[[spec$treat.name]]
  if(!all(treatment %in% 0:1)) stop("This adapter requires 0/1 treatment")
  if(!spec$outcome_type %in% c("survival","binary","continuous")) stop("Unsupported model")
  existence <- vapply(members,function(ix) {
    if(length(unique(treatment[ix]))<2L) return("missing treatment arm")
    if(spec$outcome_type=="continuous") return("")
    y <- if(spec$outcome_type=="survival") data[[spec$event.name]] else data[[spec$outcome.name]]
    cells <- native$.fs_binary_cells(y[ix],treatment[ix])
    reason <- native$.fs_existence_reason(spec$effect_measure,cells)
    if(is.null(reason)) "" else reason
  },"")
  # A failed native existence check removes that fit from the working family.
  estimable <- which(existence=="")
  asm <- native$.fs_mr_assemble(data,members[estimable],spec)
  beta <- se <- rep(NA_real_,2L*G)
  Psi <- matrix(NA_real_,nrow(data),2L*G)
  valid <- is.finite(asm$beta_hat) & is.finite(asm$sigma_D) & asm$sigma_D>0 &
           colSums(!is.finite(asm$B))==0
  id <- estimable[which(asm$keep)[valid]]
  beta[id] <- asm$beta_hat[valid]; se[id] <- asm$sigma_D[valid]; Psi[,id] <- asm$B[,valid,drop=FALSE]
  s <- seq_len(G); comp <- G+s
  colnames(Psi) <- c(names(candidates),paste0(names(candidates),"^c"))
  list(beta_sub=beta[s],beta_comp=beta[comp],se_sub=se[s],se_comp=se[comp],Psi=Psi,
    covariance=crossprod(Psi),labels=names(candidates),candidates=candidates,
    complement_members=comps,log_scale=asm$log_scale,existence=existence,
    missing_screen_fit=which(existence[s]=="" & !is.finite(beta[s])),subject_id=subject_id)
}

# Strict first-stage floor and the actual rounded closed-form consistency rule.
# The order (fewest cuts first, stable native enumeration order) resolves ties.
mr_exp_forest_selector <- function(fit,K,focus=c("maxeffCons","maxeff"),effect_floor=NULL,
                                   consistency_floor=NULL,p_star=NULL,digits=2L) {
  focus <- match.arg(focus)
  G <- length(K)
  if(length(fit$missing_screen_fit)) stop("Native closed-form fit unavailable; split fallback is outside this adapter")
  stopifnot(G==length(fit$beta_sub),all(is.finite(K)),all(K>=1L))
  screen <- focus=="maxeffCons"
  if(screen) {
    stopifnot(length(effect_floor)==1L,is.finite(effect_floor),length(consistency_floor)==1L,
              is.finite(consistency_floor),length(p_star)==1L,p_star>0,p_star<=1,
              length(digits)==1L,is.finite(digits),digits>=0,digits==as.integer(digits))

  }
  priority <- order(K,seq_len(G))
  function(states,return_eligibility=FALSE) {
    stopifnot(is.matrix(states),nrow(states)==G)
    eligible <- is.finite(states) & is.finite(fit$se_sub)
    if(screen) {
      rate <- 2*pnorm((states-consistency_floor)/fit$se_sub)-1
      rate[is.finite(rate) & rate<0] <- 0
      eligible <- eligible & states>effect_floor & round(rate,digits)>=p_star
    }
    eligible[is.na(eligible)] <- FALSE
    if(return_eligibility) return(eligible)
    states[!eligible] <- -Inf
    h <- priority[max.col(t(states[priority,,drop=FALSE]),ties.method="first")]
    h[colSums(eligible)==0] <- NA_integer_
    h
  }
}

# The native observation allows zero or one usable draw. Calibration parents
# retain the separate two-usable-inner-draw rule in mr_exp_calibration_bank().
mr_exp_observed_replay_state <- function(fit, selector, h, observed_bank,
                                         discovery=NULL, keep_winners=FALSE,
                                         record_selection=FALSE) {
  n <- nrow(fit$Psi)
  G <- length(fit$beta_sub)
  observed <- mr_exp_calibration_bank(fit,matrix(0,n,1),observed_bank,
                                      select=selector,record_selection=record_selection,
                                      discovery=discovery,keep_winners=TRUE)
  # The blocked calibration-state contract requires two usable inner draws.
  # At the observation, retain the package's separate finite-bank convention:
  # one usable draw still defines the two means; zero usable complement draws
  # leave a fitted complement at its unadjusted center with Wald fallback.
  if(any(c(observed$n_inner_sub,observed$n_inner_comp)<2L)) {
    native <- asNamespace("forestsearch")
    increments <- crossprod(fit$Psi,observed_bank)
    winners <- attr(observed, "inner_winners")[,1L]
    for(j in 1:2) {
      suffix <- c("sub","comp")[j]
      if(observed[[paste0("n_inner_",suffix)]]>=2L) next
      offset <- (j-1L)*G
      id <- h+offset
      if(!is.finite(c(fit$beta_sub,fit$beta_comp)[id])) next
      selected <- increments[cbind(winners+offset,seq_along(winners))]
      fixed <- increments[id,]
      ok <- which(is.finite(selected) & is.finite(fixed))
      a <- mean(selected[ok]); b <- mean(fixed[ok])
      observed[[paste0("bias_",suffix,"_selection")]] <- a
      observed[[paste0("bias_",suffix,"_fixed")]] <- b
      observed[[paste0("mr_",suffix)]] <- if(length(ok)) c(fit$beta_sub,fit$beta_comp)[id]-a-b else
        if(j==2L) fit$beta_comp[h] else NA_real_
      ij <- native$.fs_mr_ij_var(observed_bank,a+b-selected-fixed,ok)
      v <- native$.fs_mr_se_from_ij(ij,c(fit$se_sub,fit$se_comp)[id])
      observed[[paste0("ij_",suffix,"_used")]] <- v$var
      observed[[paste0("ij_",suffix,"_se")]] <- v$se
      observed[[paste0("ij_",suffix,"_source")]] <- v$source
    }
  }
  if (!keep_winners) attr(observed, "inner_winners") <- NULL
  observed
}

# All three banks are explicit. The observed bank is the one used for the
# native two-term correction; the other banks are the outer states and their
# common inner draws. The blocked engine recomputes admission at each level.
mr_exp_forest_layers <- function(fit,selector,observed_bank,star,inner,
                                 discovery=NULL,keep_winners=FALSE) {
  n <- nrow(fit$Psi)
  observed_bank <- mr_exp_mr_calibration_validate_bank(observed_bank,"observed_bank",n,2L)
  star <- mr_exp_mr_calibration_validate_bank(star,"star",n,20L)
  inner <- mr_exp_mr_calibration_validate_bank(inner,"inner",n,2L)
  G <- length(fit$beta_sub)
  joint <- mr_exp_replay_coordinates(fit, discovery, list(observed_bank, star, inner))
  rows <- joint$selection_rows
  observation <- matrix(joint$values[rows], ncol=1L,
                        dimnames=list(colnames(joint$Psi)[rows], NULL))
  h <- mr_exp_replay_select(selector, observation, G)
  if(is.na(h)) return(list(status="no_observed_winner",winner=h))
  observed <- mr_exp_observed_replay_state(fit, selector, h, observed_bank, discovery,
                                           keep_winners, record_selection=TRUE)
  states <- mr_exp_calibration_bank(fit,star,inner,select=selector,record_selection=TRUE,
                                    discovery=discovery,keep_winners=keep_winners)
  probs <- c(.95,.05,.975,.025)
  qi <- lapply(list(selected=states$T_sub,complement=states$T_comp),function(x)
    setNames(vapply(probs,function(p)mr_exp_mr_calibration_quantile(x,p),numeric(1)),as.character(probs)))
  qo <- mr_exp_ordinary_quantiles(fit,states,probs)
  obs <- list(selected_index=h,sub_mr=observed$mr_sub,comp_mr=observed$mr_comp,
              sub_ij_se=observed$ij_sub_se,comp_ij_se=observed$ij_comp_se)
  # A missing fitted coordinate makes full-family simultaneous inference unavailable.
  full <- all(is.finite(fit$se_sub)) && all(is.finite(fit$se_comp))
  sim <- if(full) mr_exp_mr_calibration_simultaneous(fit,star) else
    list(lower_critical=NA_real_,upper_critical=NA_real_,two_sided_critical=NA_real_,
         scale_sub=fit$se_sub,scale_comp=fit$se_comp)
  ordinary <- mr_exp_ordinary_limits(fit,h,c(obs$sub_mr,obs$comp_mr),qo)
  endpoints <- mr_exp_mr_calibration_interval_rows(fit,obs,qi,NULL,sim)
  list(status=if(all(is.finite(c(obs$sub_mr,obs$comp_mr)))) "ok" else "target_unavailable",
    winner=h,observed=observed,states=states,critical=list(ij=qi,ordinary=qo,simultaneous=sim),
    intervals=rbind(endpoints[,names(ordinary)],ordinary),full_family_available=full)
}

# Observed clinical analysis for the event-screened Cox identifier. Keep the
# observed information mask explicit so it cannot be confused with a baseline
# restriction or an implicit choice of multiplier family.
mr_exp_forest_observed <- function(data,variables,spec,maxk=2L,n.min=60L,minp=.025,
                                   jcuts=NULL,cut_args=list(),d0.min=10L,d1.min=10L,
                                   effect_floor,consistency_floor,p_star,digits=2L) {
  stopifnot(identical(spec$outcome_type,"survival"))
  family <- mr_exp_forest_family(data,variables,maxk,n.min,minp,"maxeffCons",jcuts,cut_args)
  rows <- family$ledger[family$ledger$status=="eligible",,drop=FALSE]
  counts <- mr_exp_forest_event_counts(data,family$candidates,spec$treat.name,spec$event.name,
                                       d0.min,d1.min)
  stopifnot(identical(rows$label,counts$label))
  rows <- cbind(rows,counts[,c("d0","d1","event_eligible")])
  retained <- which(rows$event_eligible)
  result <- list(family=family,criteria=rows,retained=retained,winner=NA_integer_,
                 expression=NA_character_,passed=integer())
  if(!length(retained)) return(result)
  fit <- mr_exp_forest_fit(data,family$candidates[retained],spec)
  select <- mr_exp_forest_selector(fit,rows$K[retained],"maxeffCons",effect_floor,
                                   consistency_floor,p_star,digits)
  result$fit <- fit
  result$select <- select
  result$winner <- select(matrix(fit$beta_sub,ncol=1L))
  # Read the same qualification map used by the per-state selector.
  pass <- select(matrix(fit$beta_sub,ncol=1L),return_eligibility=TRUE)
  result$passed <- which(pass[,1L])
  if(!is.na(result$winner)) result$expression <- rows$expression[retained[result$winner]]
  result
}

# Explicit analysis contract. Thresholds supplied here are on the coefficient
# comparison scale, as in the native resolved admission object.
mr_exp_forest_analyze <- function(data,variables,spec,observed_bank,star,inner,
                                  focus=c("maxeffCons","maxeff"),maxk=2L,n.min=60L,
                                  minp=.025,jcuts=NULL,cut_args=list(),effect_floor=NULL,
                                  consistency_floor=NULL,p_star=NULL,digits=2L,
                                  d0.min=0L,d1.min=0L,event_replay=NULL) {
  focus <- match.arg(focus)
  minima <- c(d0.min,d1.min)
  stopifnot(length(minima)==2L,all(is.finite(minima)),all(minima>=0 & minima==floor(minima)))
  if(any(minima>0L)) {
    if(!identical(focus,"maxeffCons") || !identical(event_replay,"condition_on_observed")) {
      stop("Positive event minima require maxeffCons and an explicit event_replay choice. ",
           "The supported conditional construction is 'condition_on_observed'.")
    }
    prep <- mr_exp_forest_observed(data,variables,spec,maxk,n.min,minp,jcuts,cut_args,
                                   d0.min,d1.min,effect_floor,consistency_floor,p_star,digits)
    ans <- if(!length(prep$retained)) list(status="empty_information_family",winner=NA_integer_) else
      mr_exp_forest_layers(prep$fit,prep$select,observed_bank,star,inner)
    return(c(ans,list(family=prep$family,criteria=prep$criteria,retained=prep$retained,
      fit=prep$fit,passed=prep$passed,expression=prep$expression,event_replay=event_replay)))
  }
  family <- mr_exp_forest_family(data,variables,maxk,n.min,minp,focus,jcuts,cut_args)
  if(!length(family$candidates)) return(list(status="empty_family",family=family))
  fit <- mr_exp_forest_fit(data,family$candidates,spec)
  K <- family$ledger$K[family$ledger$status=="eligible"]
  select <- mr_exp_forest_selector(fit,K,focus,effect_floor,consistency_floor,p_star,digits)
  result <- mr_exp_forest_layers(fit,select,observed_bank,star,inner)
  c(result,list(family=family,fit=fit))
}
