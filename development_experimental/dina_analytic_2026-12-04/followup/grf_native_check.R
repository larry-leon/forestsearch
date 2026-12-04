# Run from the forestsearch root. Regenerate just the six native k=0 nonselections.
stopifnot(identical(system2("git", c("branch", "--show-current"), stdout=TRUE),
                    "experimental/mr-development"),
          identical(normalizePath(getwd()), normalizePath("~/Documents/GitHub/forestsearch")))
study <- "development_experimental/learner_table1_2026-12-03"
out <- "development_experimental/dina_analytic_2026-12-04/followup"
source(file.path(study, "trial.R"))
source("R/grf_subgroup_labels.R")
records <- readRDS(file.path(study, "results/production_records.rds"))
keys <- subset(records, k == 0 & learner == "GRF" & method == "Unadjusted" &
               target == "selected" & selection == "none")$replicate_id
stopifnot(length(keys) == 6L, !anyDuplicated(keys))
save_table <- function(x, filename) {
  for (nm in names(x)[vapply(x,is.double,logical(1))]) x[[nm]] <- sprintf("%.17g", x[[nm]])
  write.csv(x, file.path(out, filename), row.names=FALSE, na="")
}
strata <- rbind(c(1,1), c(1,0), c(0,1), c(0,0))
colnames(strata) <- c("X1","X2")
ns <- c(20,40,80,260)
design <- strata[rep(1:4, ns),,drop=FALSE]
native_rules <- function(x, dr) {
  rbind(.grf_dr_candidates(x, dr, n_min=60L), .grf_dr_candidates_d2(x, dr, n_min=60L))
}
rules <- native_rules(design, matrix(0,400,2))
labels <- function(v, dir, cut) if (is.na(v)) character() else
  paste(v, if (dir == "left") "<=" else ">", cut)
test_cut <- function(v, dir, cut) if (is.na(v)) rep(TRUE,4L) else
  if (dir == "left") strata[,v] <= cut else strata[,v] > cut
ledger <- do.call(rbind, lapply(seq_len(nrow(rules)), function(j) {
  r <- rules[j,]
  h <- as.integer(test_cut(r$v1,r$d1,r$c1) & test_cut(r$v2,r$d2,r$c2))
  data.frame(row=j, label=paste(c(labels(r$v1,r$d1,r$c1), labels(r$v2,r$d2,r$c2)),collapse=" & "),
             s11=h[1], s10=h[2], s01=h[3], s00=h[4], size=r$size,
             class=if(r$size==60) "g1" else if(r$size==100) "g2" else paste0("other_",r$size))
}))
membership <- as.matrix(ledger[c("s11","s10","s01","s00")])
stopifnot(nrow(ledger)==8L, all(membership %*% ns == ledger$size), nrow(unique(membership)) == 6L)
ledger$first_identical_row <- match(apply(membership,1,paste,collapse=""),apply(membership,1,paste,collapse=""))
save_table(ledger,"grf_ledger.csv")

RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(681203L)
stream <- .Random.seed
indices <- 3L*(keys-1L)+2L
details <- list()
observed <- list()
for (i in seq_len(max(indices))) {
  if (i %in% indices) {
    id <- keys[match(i,indices)]
    seed <- learner_table1_seeds(0L,id,"GRF")[1L]
    d <- learner_table1_generate(0L,stream)$observed
    x <- as.matrix(d[c("X1","X2")])
    stopifnot(all(design==x))
    f <- grf::causal_forest(x,-d$Y,d$A,W.hat=rep(.5,nrow(d)),tune.parameters="none",
                            num.threads=2L,seed=seed)
    dr <- policytree::double_robust_scores(f)
    v <- 2*d$A-1
    m <- -as.numeric(f$Y.hat)
    stopifnot(max(abs(dr[,1]-dr[,2]-2*v*(d$Y-m))) < 1e-10)
    rules_i <- native_rules(x,dr)
    stopifnot(identical(rules_i[names(rules)!="effect"],rules[names(rules)!="effect"]))
    h <- membership[,rep(1:4,ns),drop=FALSE]
    cval <- as.numeric(h %*% (2*v*d$Y)) / ledger$size
    error <- as.numeric(h %*% (2*v*m)) / ledger$size
    stopifnot(max(abs(rules_i$effect-cval+error)) < 1e-10)
    maxc <- max(cval)
    maxg <- max(rules_i$effect)
    stopifnot(!(maxc >= 0 && maxg >= 0))
    status <- if(maxc < 0 && maxg < 0) "both_closed" else
      if(maxc < 0) "clinical_only_closed" else "dr_only_closed"
    details[[length(details)+1L]] <- data.frame(replicate_id=id,rule=ledger$row,
       clinical=cval, oob_remainder=error, discovery=rules_i$effect)
    observed[[length(observed)+1L]] <- data.frame(k=0L,replicate_id=id,stream_index=i,
       learner_seed=seed, max_clinical=maxc,max_discovery=maxg, max_abs_oob=max(abs(error)),
       clinical_winner=which.max(cval),discovery_winner=which.max(rules_i$effect),status=status)
  }
  stream <- parallel::nextRNGStream(stream)
}
save_table(do.call(rbind,details),"grf_six_rule_scores.csv")
save_table(do.call(rbind,observed),"grf_six_nonselections.csv")
