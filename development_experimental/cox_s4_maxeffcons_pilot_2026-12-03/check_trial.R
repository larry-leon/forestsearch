args <- commandArgs(TRUE)
run <- args[1]; code <- args[2]; out <- args[3]
pkgload::load_all(".",quiet=TRUE)
source(file.path(code,"s4_config.R"))
source("development_experimental/mr_exp/mr_exp_forest_identifier.R")
dgm <- readRDS(file.path(run,"dgm.rds"))
path <- file.path(run,"trial_01.rds")
if(file.exists(path)) df <- readRDS(path) else {
  df <- s4_trial(dgm,1L)
  saveRDS(df,path)
}
observed <- mr_exp_forest_observed(df,s4_variables,s4_spec,jcuts=list(er=10),cut_args=s4_cuts,
 effect_floor=log(.90),consistency_floor=log(.80),p_star=.90)
family <- observed$family
ledger <- observed$criteria
# Compare every preserved expression against the native population rule parser
# on the original subjects before using it out of sample.
parse_rule <- getFromNamespace(".fs_resolve_membership","forestsearch")
for(i in seq_len(nrow(ledger))) {
  v <- parse_rule(df,ledger$expression[i])
  stopifnot(v$status=="ok",identical(which(v$in_region),family$candidates[[i]]))
}
eligible <- ledger$event_eligible
fit <- observed$fit
h <- observed$winner
beta <- fit$beta_sub
pass <- which(is.finite(beta) & beta>log(.90) &
              round(pmax(0,2*pnorm((beta-log(.80))/fit$se_sub)-1),2)>=.90)
ref <- if(length(pass)) pass[order(-beta[pass],ledger$K[eligible][pass],pass)[1]] else NA_integer_
stopifnot(identical(unname(h),unname(ref)),identical(pass,observed$passed))
# Full historical public observed search for comparison (no MR and no bootstrap).
live <- forestsearch::forestsearch(df.analysis=df,confounders.name=s4_variables,outcome.name="y_sim",
 event.name="event_sim",treat.name="treat_sim",id.name="id",is.RCT=TRUE,sg_focus="maxeffCons",
 subgroup_method="consistency",hr.threshold=.90,hr.consistency=.80,pconsistency.threshold=.90,
 consistency_method="resample",fs.splits=400L,n.min=NULL,d0.min=10L,d1.min=10L,
 use_lasso=FALSE,use_grf=FALSE,use_twostage=TRUE,use_dina=FALSE,maxk=2L,
 conf_force=s4_cuts$conf_force,conf.cont_jcuts=list(er=10),stop_threshold=NULL,
 seedit=8316952L,quiet=TRUE,details=FALSE,mr_inference=FALSE,
 parallel_args=list(plan="sequential",workers=1,show_message=FALSE))
row <- if(is.na(h)) NULL else ledger[which(eligible)[h],]
# Reserved ID 1 has a unique public winner, independently counted above.
stopifnot(length(row)>0L,identical(row$expression,paste(live$sg.harm,collapse=" & ")),
          setequal(which(live$grp.consistency$sg.harm.id==1L),fit$candidates[[h]]))
print(list(baseline=nrow(ledger),event_eligible=sum(eligible),screen_pass=length(pass),winner=row,
 historical_rule=live$sg.harm))
write.csv(ledger,file.path(out,"id01_family.csv"),row.names=FALSE)
write.csv(as.data.frame(table(family$ledger$status)),file.path(out,"id01_preprocessing.csv"),row.names=FALSE)
stopifnot(!anyDuplicated(vapply(family$candidates,paste,collapse=",",FUN.VALUE="")))
write.csv(data.frame(id=1L,baseline=nrow(ledger),admissible=sum(eligible),passed=length(pass),
 duplicate_K_n=sum(duplicated(ledger[c("K","n")])),winner=if(length(row)) row$expression else NA_character_,
 historical_winner=paste(live$sg.harm,collapse=" & ")),file.path(out,"id01_observed.csv"),row.names=FALSE)
# If nothing is selected this trial still tests scoring on a prespecified
# admissible expression, without manufacturing a selected target.
score_rule <- if(length(row)) row$expression else ledger$expression[which(eligible)[1]]
frame <- readRDS(file.path(run,"evaluation_frame.rds"))
score <- fs_betaHhat_one(score_rule,frame,focus="harm",outcome_type="survival")
region <- parse_rule(frame,score_rule)$in_region
direct <- do.call(rbind,lapply(list(selected=region,complement=!region),function(ix) {
 f <- survival::coxph(survival::Surv(y_sim,event_sim)~treat_sim,data=frame[ix,],ties="efron",robust=TRUE)
 c(beta=unname(coef(f)),frame_se=sqrt(unname(vcov(f)[1,1])),n=sum(ix))
}))
stopifnot(max(abs(direct[,"beta"]-log(c(score$betaHhat_H,score$betaHhat_Hc))))<1e-10)
print(direct)
write.csv(data.frame(id=1L,expression=score_rule,observed_winner=!is.null(row),target=rownames(direct),
 direct,from_helper=log(c(score$betaHhat_H,score$betaHhat_Hc))),file.path(out,"id01_scoring.csv"),row.names=FALSE)
