# Read-only inspection of historical summary files from the forestsearch root.
folders <- c("gbsg_redux","gbsg_020")
tags <- list(c("fs_maxeffCons_fb_mr","grf_t1_t2","dina_t1_t2"),
             c("fs_maxeffCons_fb_mr","grf_eff_fb_mr","dina_eff_fb_mr"))
ordered <- function(d,ids) {
  i <- match(ids,d$sim_id)
  stopifnot(!anyNA(i),!anyDuplicated(d$sim_id))
  as.integer(d$n_true[i])
}
counts <- list()
for(i in seq_along(folders)) {
  paths <- file.path("quarto","simulations",folders[i],"results",
    paste0(tags[[i]],"_m1_h10_knoise0_n500_combined_1_500.rds"))
  inputs <- lapply(paths,readRDS)
  sizes <- lapply(inputs,function(x) ordered(x$results,1:500))
  counts[[i]] <- sizes[[1]]
  for(j in seq_along(inputs)) {
    x <- inputs[[j]]; m <- x$meta
    cat(paths[j],"\nSHA256",unname(tools::sha256sum(paths[j])),
      "\nMD5",unname(tools::md5sum(paths[j])),"\n",
      "metadata:",paste(intersect(c("pkg_version","forestsearch_version","version","sg_focus","consistency_method","n_sample","seed_base","subgroup_method"),names(m)),
      unlist(m[intersect(c("pkg_version","forestsearch_version","version","sg_focus","consistency_method","n_sample","seed_base","subgroup_method"),names(m))]),sep="=",collapse="; "),
      "\ncomponents:",paste(names(x),collapse=","),
      "\nrows:",nrow(x$results),"; n_true matches within series against forest search:",
      sum(sizes[[j]][1:30]==sizes[[1]][1:30]),"/30,",sum(sizes[[j]]==sizes[[1]]),"/500\n\n")
  }
}
cat("Cross-series forest-search n_true matches:",sum(counts[[1]][1:30]==counts[[2]][1:30]),
  "/30,",sum(counts[[1]]==counts[[2]]),"/500\n")
paths <- file.path("quarto","simulations","gbsg_020",
 paste0("sim_fs_maxeffCons_fb_mr_m1_h10_knoise0_n500_",c("batch_1_50","combine_1_500"),".qmd"))
for (p in paths) cat(p,"git blob",system2("git",c("hash-object",p),stdout=TRUE),"\n")
