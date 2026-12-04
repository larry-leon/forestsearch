# Synthetic interface fixtures. The two-subject columns check matrix shape,
# row order and coordinate bookkeeping only; they represent no fitted learner.
pkgload::load_all(".", quiet=TRUE)
for (file in c("mr_exp_blocked_calibration", "mr_exp_mr_calibration",
               "mr_exp_forest_identifier")) {
  source(file.path("development_experimental", "mr_exp", paste0(file, ".R")))
}

ids <- c("subject-b", "subject-a")
fit <- list(beta_sub=.25, beta_comp=-.2, subject_id=ids,
            Psi=matrix(c(.025, -.025, .05, -.05), nrow=2,
                       dimnames=list(ids, c("group", "complement"))))
discovery <- list(value=c(gate=.1, fixed=0),
                  Psi=matrix(c(-.2, .2, 0, 0), nrow=2,
                             dimnames=list(ids, c("gate", "fixed"))))
star <- matrix(0, 2, 1, dimnames=list(ids, "parent"))
inner <- cbind(zero=c(0, 0), close=c(1, -1))
rownames(inner) <- ids
selector <- function(clinical, auxiliary) {
  stopifnot(is.matrix(clinical), is.matrix(auxiliary), nrow(clinical)==1L,
            ncol(clinical)==ncol(auxiliary), rownames(auxiliary)[1L]=="gate")
  unname(ifelse(auxiliary["gate", ] >= 0, 1L, NA_integer_))
}
replay <- function(d=discovery, s=star, m=inner, f=fit) {
  mr_exp_calibration_bank(f, s, m, ij=FALSE, select=selector, discovery=d,
                          keep_winners=TRUE)
}
one <- discovery
one$value <- one$value["gate"]
one$Psi <- one$Psi[, "gate", drop=FALSE]
for (d in list(one, discovery)) {
  ans <- replay(d)
  stopifnot(ans$selected_index==1L,
            identical(attr(ans, "inner_winners"), matrix(c(1L, NA_integer_), 2, 1)),
            ans$n_inner_sub==1L, ans$n_inner_comp==1L)
}
stopifnot(identical(replay(), replay(s=unname(star), m=unname(inner))))
cat("PASS one clinical candidate, one or two discovery coordinates, one outer column, two inner columns. Explicit zero increments preserve the observed winner. Named and positional banks agree.\n")

reject <- function(expr) {
  stopifnot(inherits(try(force(expr), silent=TRUE), "try-error"))
}
bad <- discovery
bad$Psi <- bad$Psi[2:1, , drop=FALSE]
reject(replay(bad))
bad$Psi <- unname(discovery$Psi)
reject(replay(bad))
bad$Psi <- discovery$Psi[, 2:1, drop=FALSE]
reject(replay(bad))
bad$Psi <- discovery$Psi
bad$Psi[1, 1] <- NA_real_
reject(replay(bad))
bad$Psi <- NULL
reject(replay(bad))
bad <- discovery
bad$value[1] <- Inf
reject(replay(bad))
reject(replay(s=star[2:1, , drop=FALSE]))
reject(replay(m=inner[2:1, , drop=FALSE]))
bad_fit <- fit
bad_fit$subject_id <- rev(ids)
reject(replay(f=bad_fit))
bad_fit$subject_id <- c(ids[1L], ids[1L])
reject(replay(f=bad_fit))
bad_fit$subject_id <- NULL
rownames(bad_fit$Psi) <- NULL
reject(replay(f=bad_fit))
cat("PASS 11 malformed joint inputs rejected, including missing discovery contributions, inconsistent subject/coordinate identities, nonfinite discovery inputs and permuted named banks.\n")

# Close the gate on all but zero or one of the observed MR draws. Compare the
# native sparse-observation fallback with the distinct calibration-root rule.
fit$se_sub <- sqrt(sum(fit$Psi[,1L]^2))
fit$se_comp <- sqrt(sum(fit$Psi[,2L]^2))
outer <- star[,rep(1L,20L),drop=FALSE]
closed <- inner[,c("close","close"),drop=FALSE]
observe <- function(bank) {
  mr_exp_forest_layers(fit, selector, bank, outer, bank, discovery=discovery)
}
z0 <- observe(closed)
z1 <- observe(inner)
stopifnot(z0$observed$n_inner_sub==0, z0$observed$n_inner_comp==0,
          is.na(z0$observed$mr_sub), z0$observed$mr_comp==fit$beta_comp,
          z0$observed$ij_comp_source=="wald_fallback",
          z1$observed$n_inner_sub==1, z1$observed$n_inner_comp==1,
          z1$observed$mr_sub==fit$beta_sub, z1$observed$mr_comp==fit$beta_comp,
          z1$observed$ij_sub_source=="wald_fallback",
          all(is.na(z1$states$T_sub)), all(is.na(z1$states$T_comp)))
cat("PASS zero and one joint-gate-usable observed draws follow the native fallback; neither bank supplies finite calibration roots.\n")
