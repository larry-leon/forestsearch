# Block E recheck (harness corrections, recorded beside the first results):
#  * E7 non-sequential and character IDs: blockE.R compared transformed IDs with
#    the base run's original IDs, which can never be equal. Here the selected
#    rows are compared by row position (row order is unchanged in both variants).
#  * E6: which rows were unavailable (blockE.R's add() did not keep the reasons).
source("development_experimental/forest_ci_stress_2026-12-08/common.R")
OUT <- file.path(HERE, "results", "E")
base <- analyze(gbsg_case(), "E7r_base", 0L, 1L, keep_res = TRUE)
bsel <- sort(base$res$members$selected)
rows <- list()
for (v in c("non-sequential numeric IDs", "character IDs")) {
  cs <- gbsg_case()
  cs$df$id <- if (v == "character IDs") sprintf("S%04d", cs$df$id) else cs$df$id * 7L + 1000L
  a <- analyze(cs, paste0("E7r_", v), 1000L, 2026120809L, keep_res = TRUE)
  rows[[v]] <- data.frame(case = "E7", variant = v, ran = is.na(a$row$error_kind), finding = a$row$finding,
                          same_rows_as_base = identical(sort(a$res$members$selected), bsel),
                          subject_id_matches_df = identical(a$res$subject_id, as.character(cs$df$id)),
                          winner = a$row$winner, k3_states_disagree = a$row$k3_states_disagree, rows_available = a$row$rows_available)
}
utils::write.csv(do.call(rbind, rows), file.path(OUT, "E7_ids_recheck.csv"), row.names = FALSE)
print(do.call(rbind, rows))
