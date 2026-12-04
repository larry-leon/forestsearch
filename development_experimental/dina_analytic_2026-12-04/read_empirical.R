# Flatten the two established one-sided bounds from the frozen campaign.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
x <- readRDS(args[[1L]])
x <- subset(x, learner == "DINA" & method %in% c("Unadjusted", "MR-IJ normal"))
x <- x[order(x$k, x$replicate_id), ]
core <- subset(x, target == "selected" & method == "Unadjusted",
               select = c(k, replicate_id, n_selected, selection))
stopifnot(all(core$selection %in% c("g1", "g2", "other", "none")),
          all(core$n_selected[core$selection == "none"] == 0),
          all(core$n_selected[core$selection == "g1"] == 60),
          all(core$n_selected[core$selection == "g2"] == 100))
for (t in c("selected", "complement")) {
  u <- x[x$target == t & x$method == "Unadjusted", ]
  m <- x[x$target == t & x$method == "MR-IJ normal", ]
  for (z in list(u, m)) {
    stopifnot(identical(z$k, core$k), identical(z$replicate_id, core$replicate_id),
              identical(z$n_selected, core$n_selected), identical(z$selection, core$selection))
  }
  stopifnot(identical(u$mr, m$mr), identical(u$truth, m$truth))
  cols <- list(truth = u$truth, naive = u$unadjusted, mr = m$mr,
               lower_naive = u$lower_95, lower_mr = m$lower_95)
  for (nm in names(cols)) core[[paste(t, nm, sep = "_")]] <- cols[[nm]]
}
for (nm in names(core)) if (is.double(core[[nm]])) {
  v <- core[[nm]]
  core[[nm]] <- ifelse(is.finite(v), sprintf("%.17g", v), NA_character_)
}
write.csv(core, args[[2L]], row.names = FALSE, na = "")
