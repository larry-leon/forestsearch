# Generator/assessment frame only. Run from the forestsearch root.
args <- commandArgs(TRUE)
stopifnot(length(args)==1L)
out <- args[1]; dir.create(out,recursive=TRUE,showWarnings=FALSE)
pkgload::load_all(".",quiet=TRUE)
RNGkind("Mersenne-Twister","Inversion","Rejection")
# Verbatim calls from the revised batch generator's build-dgm chunk.
k_inter <- calibrate_k_inter(target_hr_harm=1.0,model="alt",use_ahr=FALSE)
dgm <- setup_gbsg_dgm(model="alt",k_inter=k_inter,n_super=100000L,seed=8316951L)
dgm <- compute_dgm_cde(dgm)
frame <- fs_build_eval_frame(dgm,outcome_type="survival",eval_seed=20260628L,
                            analysis_time=84,cens_adjust=log(1.5))
check <- fs_betaHhat_theta_dagger_check(frame,outcome_type="survival",harm.name="flag_harm",
                                       outcome.name="y_sim",event.name="event_sim",treat.name="treat_sim")
stopifnot(nrow(frame)==100000L)
print(list(k_inter=k_inter,dgm_H=dgm$hr_H_true,dgm_Hc=dgm$hr_Hc_true,frame=check))
saveRDS(dgm,file.path(out,"dgm.rds"))
saveRDS(frame,file.path(out,"evaluation_frame.rds"))
write.csv(data.frame(k_inter=k_inter,dgm_H=dgm$hr_H_true,dgm_Hc=dgm$hr_Hc_true,
 frame_H=unname(check[["thetaDagger_H"]]),frame_Hc=unname(check[["thetaDagger_Hc"]])),
 file.path(out,"dgm_check.csv"),row.names=FALSE)
