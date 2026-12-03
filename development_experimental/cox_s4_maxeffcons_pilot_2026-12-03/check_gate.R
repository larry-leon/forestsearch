# A paired diagnostic of the historical event-family discrepancy, with no interval calibration.
args <- commandArgs(TRUE)
run <- args[1]; study <- args[2]; out <- args[3]
pkgload::load_all(".",quiet=TRUE)
source("development_experimental/mr_exp/mr_exp_forest_identifier.R")
source(file.path(study,"s4_config.R"))
df <- readRDS(file.path(run,"trial_01.rds"))
family <- s4_family(df)
ledger <- subset(family$ledger,status=="eligible")
count <- mr_exp_forest_event_counts(df,family$candidates,"treat_sim","event_sim")
# Three explicit event boundaries.
d <- data.frame(arm=rep(0:1,each=11),event=rep(1L,22))
boundary <- mr_exp_forest_event_counts(d,list(a=c(1:9,12:22),b=c(1:10,12:21),
  c=c(1:11,12:20)),"arm","event")
stopifnot(identical(boundary$event_eligible,c(FALSE,TRUE,FALSE)))
fit <- mr_exp_forest_fit(df,family$candidates,s4_spec)
G <- length(family$candidates)
RNGkind("L'Ecuyer-CMRG"); set.seed(20261203L)
M <- 256L
bank <- matrix(rnorm(nrow(df)*M),nrow(df),M)
states <- fit$beta_sub + crossprod(fit$Psi[,seq_len(G),drop=FALSE],bank)
select <- mr_exp_forest_selector(fit,ledger$K,effect_floor=log(.9),
                                 consistency_floor=log(.8),p_star=.9)
permissive <- select(states)
states[!count$event_eligible,] <- -Inf
restricted <- select(states)
changed <- !((is.na(permissive)&is.na(restricted)) |
             (!is.na(permissive)&!is.na(restricted)&permissive==restricted))
stopifnot(all(count$event_eligible[na.omit(restricted)]))
unqualified <- sum(!count$event_eligible[na.omit(permissive)])
summary <- data.frame(id=1L,probe_draws=M,baseline=G,meet_minima=sum(count$event_eligible),
                     unrestricted_none=sum(is.na(permissive)),restricted_none=sum(is.na(restricted)),
                     unrestricted_ineligible_winner=unqualified,different_identity=sum(changed))
stopifnot(summary$different_identity==15L,summary$unrestricted_ineligible_winner==15L)
print(summary)
write.csv(summary,file.path(out,"id01_gate_probe.csv"),row.names=FALSE)
