# Algebraic conformance test for explicit conditioning; no pilot intervals.
pkgload::load_all(".",quiet=TRUE)
for(f in c("mr_exp_mr_calibration","mr_exp_blocked_calibration","mr_exp_forest_identifier"))
  source(file.path("development_experimental/mr_exp",paste0(f,".R")))
study <- "development_experimental/cox_s4_maxeffcons_pilot_2026-12-03"
source(file.path(study,"s4_config.R"))
df <- readRDS(file.path(study,"results","trial_01.rds"))
df$group1 <- as.integer(df$nodes>3)
df$group2 <- as.integer(df$meno==0)
RNGkind("L'Ecuyer-CMRG"); set.seed(12223)
bank <- function(n) matrix(rnorm(nrow(df)*n),nrow(df),n)
args <- list(data=df,variables=c("group1","group2"),spec=s4_spec,observed_bank=bank(40L),
 star=bank(25L),inner=bank(40L),maxk=2L,n.min=25L,d0.min=15L,d1.min=15L,
 effect_floor=-3,consistency_floor=-4,p_star=.9)
stopifnot(inherits(try(do.call(mr_exp_forest_analyze,args),silent=TRUE),"try-error"))
ans <- do.call(mr_exp_forest_analyze,c(args,list(event_replay="condition_on_observed")))
stopifnot(ans$status=="ok",sum(!ans$criteria$event_eligible)>0L,
          identical(ans$expression,ans$criteria$expression[ans$retained[ans$winner]]))
# Direct, independently event-filtered coordinates and native numerical engine.
family <- ans$family
keep <- vapply(family$candidates,function(ix) {
  d <- df[ix,]
  sum(d$event_sim[d$treat_sim==0])>=15 && sum(d$event_sim[d$treat_sim==1])>=15
},logical(1))
fit <- mr_exp_forest_fit(df,family$candidates[keep],s4_spec)
k <- family$ledger$K[family$ledger$status=="eligible"][keep]
sel <- mr_exp_forest_selector(fit,k,effect_floor=-3,consistency_floor=-4,p_star=.9)
ref <- mr_exp_forest_layers(fit,sel,args$observed_bank,args$star,args$inner)
stopifnot(identical(ans$intervals,ref$intervals),identical(ans$states,ref$states),
          identical(ans$observed,ref$observed),nrow(ans$intervals)==12L)
cat("PASS: explicit conditional interface, observed event exclusion, retained region expression, both target coordinates, all multipliers and 12 interval rows exactly match the independently filtered engine fixture. Positive minima without an explicit replay choice stop. No S4 pilot interval was computed.\n")
