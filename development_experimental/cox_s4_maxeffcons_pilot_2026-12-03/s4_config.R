s4_ids <- 1:20
s4_variables <- c("er","age","meno","pgr","nodes","size","grade")
s4_spec <- list(outcome_type="survival",effect_measure="HR",treat.name="treat_sim",
  outcome.name="y_sim",event.name="event_sim",adverse_outcome=TRUE)
s4_cuts <- list(conf_force=c("meno == 0","er <= 0","pgr <= 0"))
s4_family <- function(df) mr_exp_forest_family(df,s4_variables,maxk=2L,n.min=60L,
   minp=.025,focus="maxeffCons",jcuts=list(er=10),cut_args=s4_cuts)
s4_trial <- function(dgm,id) {
  stopifnot(length(id)==1L,id %in% s4_ids)
  # The original foreach workers used .options.future=list(seed=TRUE). Their
  # explicit set.seed(seed_base+sim_id) therefore used L'Ecuyer-CMRG.
  RNGkind("L'Ecuyer-CMRG","Inversion","Rejection")
  x <- forestsearch::simulate_from_dgm(dgm,n=500L,analysis_time=84,
    cens_adjust=log(1.5),seed=8316951L+id)
  x$id <- seq_len(nrow(x))
  as.data.frame(x[,c("id","y_sim","event_sim","treat_sim",s4_variables),drop=FALSE])
}
