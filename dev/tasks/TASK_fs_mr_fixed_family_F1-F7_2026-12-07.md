# TASK: fixed-family MR functions F1–F7 on `experimental/mr-development`

| | |
|:--|:--|
| Date | Mon 7 Dec 2026 |
| Repository | forestsearch, `/home/larryleon/Documents/GitHub/forestsearch` (pop-os) |
| Branch | `experimental/mr-development`; expected HEAD `8f739e7b342f3b23c6f15373c48332f03281b5e5` |
| Authorized by | Larry, 7 Dec 2026 (request for the Claude Code kickoff; decisions D1–D7 agreed 02:38) |
| Specification | `REQUIREMENTS_fs_mr_branch_2026-12-07_v03.md` (governing). Definitions cite `manuscript_2026-12-06_v15.qmd` by line |

## Inputs (all in `~/Downloads`)

1. `~/Downloads/TASK_fs_mr_fixed_family_F1-F7_2026-12-07.md` (this file)
2. `~/Downloads/REQUIREMENTS_fs_mr_branch_2026-12-07_v03.md`
3. `~/Downloads/manuscript_2026-12-06_v15.qmd`

## R/ call-out

This task **adds new code to `R/`**: new files with new exported functions, their roxygen documentation and export lines. It moves no existing code, changes no existing behaviour, and does not change the method; it implements the v15 definitions under agreed decisions D1–D7.

## Rules

1. **Never modify an existing function or the body of an existing file.** That includes `fs_mr_inference`, `mr_exp_forestsearch_ci`, everything in `inst/mr-exp/`, and `src/`. New functions may call existing ones unchanged.
2. The only edits allowed to existing files are:
   - added `export()` lines in `NAMESPACE`;
   - new `man/*.Rd` files for the new functions;
   - adding the new R files to a `Collate:` field in `DESCRIPTION`, only if that field exists.
3. Leave the two untracked files in `development_experimental/learner_ci_2026-12-03/gbsg_application_2026-12-04/forest_v02/` (`combine.py`, `verify_reporting.R`) untouched: do not commit, move or delete them.
4. No simulation campaign. Checks use small fixtures with small banks only.
5. Gates are stop-on-failure: on failure, stop and report what failed. Commit locally; **never push**.

## Phase 0: setup

1. Confirm the branch is `experimental/mr-development` and HEAD is `8f739e7b`.
2. Confirm `git status --porcelain` shows only the two untracked files above.
3. Copy the three inputs from `~/Downloads` into `dev/tasks/` (create it if absent) and commit them alone.

**Gate G0:** HEAD differs, or any other change is present → stop.

## Phase 1: verify the specification against source

For each row of v03 §2, confirm that the function exists at the cited file, that its signature matches, and that the cited lines say what v03 says. Pay particular attention to:
- `fs_mr_inference` 671–677;
- `mr_exp_blocked_calibration.R` 69–83, 145 and 219–233;
- `mr_exp_mr_calibration.R` 164 and 171;
- `mr_exp_forest_identifier.R` 72;
- `cox_six_screened_2026-12-03/clinical.R` 15–44.

**Gate G1:** any mismatch → stop and report it. Do not adapt the specification yourself.

## Phase 2: implement F1–F7 (v03 §3)

Put the new code in new files under `R/`, for example `R/mr_fixed_family.R`. Choose the names, prefer one consistent prefix, and record them.

| Function | Specification (v03 §3) | Notes |
|:--|:--|:--|
| F1 fitter | Prespecified family → β̂ and ŝ for subgroups and complements; Ψ n×2G; native Cox DFBETA / GLM HC3 via `.fs_mr_assemble`. Subgroup-only option | Output names must work as the `fit` argument of the private `mr_exp_calibration_bank` (`beta_sub`, `beta_comp`, `se_sub`, `se_comp`, `Psi`, `subject_id`) |
| F2 selectors | (i) argmax, first on ties; (ii) b_g ≥ t_g, t_g = max{c_screen, c_cons + z_{(1+p*)/2}ŝ_g}, inclusive and **unrounded**, ŝ_g fixed | Column-wise; one index or NA per column |
| F3 observed MR + MR-IJ normal | Supplied fit, selector and observed bank; both targets; target-specific retained sets; finite-bank IJ via `.fs_mr_ij_var` / `.fs_mr_se_from_ij` | May build on the private engine with a zero parent, as `mr_exp_observed_replay_state` does |
| F4 two-level calibration | Supplied fit, selector, first-level and inner banks, observed β̃ and s → MR-IJ and MR-SE calibrated L₁, U₁, L₂, U₂ for both targets, plus counts | Private `mr_exp_calibration_bank`, `mr_exp_ordinary_*`, `mr_exp_mr_calibration_quantile`, reached unchanged through `environment(forestsearch::mr_exp_forestsearch_ci)` |
| F5 per-family simultaneous | Separate subgroup and complement families; c_L, c_U, c₂ from the first-level bank; centre β̂ or β̃; selected ordinary SE | Also accepts a `mr_exp_forestsearch_ci()` result (its calibration fit) plus the supplied first-level bank |
| F6 unadjusted | One-sided z₀.₉₅ and two-sided z₀.₉₇₅, both targets | May be part of the F3–F5 output |
| F7 GH root (eq. 2.6) | max_g{D_g − λ(β̂_Ĥ − β̂_g)} over the observed bank; λ = n^{r−1/2}, r = 1/12 default; adjustment = mean root; bound = β̂_Ĥ − q₀.₉₅ (type 1) | — |

Gaussian multipliers throughout. Every new function is exported, with roxygen documentation.

**Gate G2:** after regenerating documentation, `git diff --stat 8f739e7b` shows only new files, added `export()` lines, new `.Rd` files and (if applicable) `Collate` additions. Anything else → stop.

## Phase 3: acceptance checks

Write the checks in a new folder, `development_experimental/fixed_family_api_2026-12-07/verify.R`. Run them against the package **built and installed into a temporary library**, not `load_all`.

Fixtures (seeded, small):
- the Table 1 design (n = 400, strata 20/40/80/260, 1:1 within strata, σ = 10, γ at k = 0);
- the Table 2 design (same strata, exponential event and censoring times as in `cox_six_screened_2026-12-03/run.R` lines 8–15, k = 0).

Banks of roughly 200/50/200.

| Check | Must hold |
|:--|:--|
| C1 | F1 output identical to private `mr_exp_forest_fit` on the same inputs (Cox and continuous MD) |
| C2 | F2(ii) identical to `six_selector` (`clinical.R` 27–36) on random states. Edge cases: at threshold → admitted; none → NA; ties → first |
| C3 | F3 agrees with `fs_mr_inference(reselection="maxeff", multiplier="gaussian", ci_method="ij", ij_residual="two_term", include_complement=TRUE)` under map (i) with the same Gaussian bank. If its internal bank cannot be reproduced exactly, use the check in `cox_six_screened_2026-12-03/run.R` 41–49 instead and record why |
| C4 | F4 identical to the private engine's "Nested MR calibrated IJ" and "Ordinary robust-SE MR" endpoints for the same fit, selector and banks |
| C5 | F5 critical values identical to `six_sim` (`clinical.R` 37–44) on the same columns and bank, for each family |
| C6 | F6 equals β̂ ∓ z·ŝ |
| C7 | F7 equals a direct transcription of eq. 2.6 (v15 lines 170–183) on the fixture |
| C8 | `git diff --stat 8f739e7b -- R/ src/ inst/` lists only new files |

**Gate G3:** any check fails → stop and report.

## Phase 4: report and commit

1. Write `development_experimental/fixed_family_api_2026-12-07/REPORT_fixed_family_api_2026-12-07.md` containing:
   - function names and files;
   - each check's result and tolerance;
   - the G2 and C8 diff stats;
   - anything deferred.
2. Commit the code, documentation, verification script and report locally. Do not push.

## Dispositions

**Authorized:**
- copying and committing the three inputs;
- new files under `R/`, `man/` and `development_experimental/fixed_family_api_2026-12-07/`;
- added `NAMESPACE` export lines;
- `Collate` additions only if that field exists;
- building and installing into a temporary library;
- local commits.

**Not authorized:**
- any change to an existing function or the body of an existing file;
- the two untracked `forest_v02` files;
- a `DESCRIPTION` version bump;
- simulation campaigns;
- pushing.
