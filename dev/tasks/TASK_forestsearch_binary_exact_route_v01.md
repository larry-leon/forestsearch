# TASK: forestsearch, exact MR route for binary outcomes (v01)

| | |
|:--|:--|
| Written | Sat 12 Dec 2026, by Claude (chat) at Larry's request |
| Repository | forestsearch, `/home/larryleon/Documents/GitHub/forestsearch` |
| Branch | `experimental/mr-development` |
| Start ref | `3e0247caec19b7c05a84e175deb0ed04a295a5fe` (2026-12-09) |
| CRAN ref | tag `v0.5.0` → `58a1c27f9f8eb22df77f5a467854a490fb6a731c` |
| Machine | pop-os |
| Sources | `HANDOFF_forestsearch_binary_exact_route_2026-12-12_v01.md` (SHA-256 `509bb966…2a43a16`); `REPORT_rev2_glm_binary_inventory_v01.md` (fs-post-selection, Claude Code, at the start ref) |
| Shape | Stage 0, read and probe only: **stops and reports.** Stage 1 runs only after Larry's go on the scope Stage 0 proposes |

## 1. Goal

Make `mr_exp_forestsearch_ci()` and the exact replay behind it work on binary outcomes, so the rev2 binary application (ACTG175) and simulation can run.

Larry's decisions (12 Dec):

| Decision | Answer |
|:--|:--|
| Identifiers | All three routes of `mr_exp_forestsearch_ci()`: forest search (`subgroup_method = "consistency"`), DINA and GRF. Forest search gets the exact binary replay; DINA and GRF are made to work on a binary outcome |
| Effect measures | Binary OR, RR and RD |
| Decided target | OR: the treatment coefficient (log odds ratio) of a treatment-only logistic fit. **No target is decided for RR or RD.** This task replays what the native search does for them and does not choose a super-population target |
| Still refused | Continuous and count outcomes, and anything that Stage 1's approved scope leaves out. Each refusal gives a clear message and has a test |

## 2. Rules for this task

1. **No function in the CRAN release is modified.** A function is in the release if its file exists at `v0.5.0`. New code goes only in files added after 0.5.0 (`R/mr_exp_*.R`, `R/fs_mr_fixed_family.R`, `inst/mr-exp/`) or in new files. If a CRAN function needs a change, make a renamed copy in an experimental file and call the copy.
2. **MR replay standard (7 Dec).** The replay implements every criterion of the native selection algorithm exactly as the native search does. A replay that leaves out a criterion is a defect, not an approximation. Standard errors are held at their observed values under perturbation. Contributions are the existing native forms. No new construction (no recomputed perturbed SE, no new variance form, no new handling of separated fits).
3. **Classification.** Every change to `R/` or `inst/` is labelled *moves existing code*, *changes behaviour* or *changes the method*. Expected: *changes behaviour* only, which means adding a binary route to experimental functions. Anything that would be a method change (for example, a contribution or variance form the native code does not already have for a measure, or a new rule for separated fits) is **not done**. It goes into the report as a proposal with its justification.
4. **Gates stop on failure.** A failed gate is a stop, even when the gate looks mis-written. Report it; do not reinterpret it and go on.
5. **Verification is this task's own test files only**, run with `devtools::load_all()` + `testthat::test_file()`. Do not run `devtools::test()`, `R CMD check`, `rcmdcheck` or `devtools::check()` in any form.
6. **Compute.** Stage 0 probes: small synthetic or ACTG175 data, sequential (`future::plan("sequential")`), at most 5 minutes each and 30 minutes in total. Stage 1 tests: at most 20 minutes of wall clock in total. **No stress run.** Any stress run is a separate go/no-go with its cells, replicates and wall clock. `load_all()` does not reach parallel workers, so probes and tests run sequentially.
7. **Do not** bump `DESCRIPTION`, add dependencies, install packages, delete files or rewrite history. Do not install forestsearch into any library (including `~/R/fs-mr-dev/`); the rebuild command goes in the report.
8. **Commits are local only; never push.** Commit the task copy as received, before anything else. Each report is committed and also copied to `~/Downloads`, never overwriting a file there (add a suffix if the name exists).
9. Run `devtools::document()` after any roxygen, `@export` or `@importFrom` change; never edit `NAMESPACE` or `man/` by hand. ASCII only in R source.

## 3. Gate G0: start state (stop on any failure)

| # | Check |
|:--|:--|
| G0.1 | The working directory is `/home/larryleon/Documents/GitHub/forestsearch` |
| G0.2 | The branch is `experimental/mr-development` and `git status --porcelain` is empty |
| G0.3 | `HEAD` is `3e0247caec19b7c05a84e175deb0ed04a295a5fe` |
| G0.4 | `git rev-parse v0.5.0^{commit}` is `58a1c27f9f8eb22df77f5a467854a490fb6a731c` |
| G0.5 | The task file's SHA-256 matches the kickoff |
| G0.6 | Find where this repository keeps task documents: use the folder that the recent "Add task spec" commits wrote to (`git log --name-only`); if there is none, use `dev/tasks/`. Copy this file there unchanged and commit it alone: "Add task spec: binary exact MR route v01 as received". Then `git diff --cached` is empty and the status is clean |

## 4. Stage 0: read and probe, then stop and report

Stage 0 writes nothing to the repository except the task copy (G0.6) and the Stage 0 report. Probes run from a scratch directory outside the repository, with `devtools::load_all("<repo>")`.

**S0.1 Survival-specific points in the exact forest-search route.** Read `R/mr_exp_forestsearch_ci.R`, `inst/mr-exp/mr_exp_forest_exact.R`, `inst/mr-exp/mr_exp_forest_identifier.R`, and everything they call, down to CRAN functions. List every point that assumes a survival outcome. Known leads: `mr_exp_forest_exact.R:44-48` (refusal), `:567-569` (hard-coded spec), `mr_exp_forest_identifier.R:236`. For each point give `path:line`, what it does, whether it is in a CRAN file, and what a binary version must do there.

**S0.2 The native binary search, for each of OR, RR and RD.** From the code, and with one small probe per measure that confirms it, record:

- the fit: model, family, link, covariates (expected: treatment only), fast path versus `glm()`, and outcome coding (`adverse_outcome` flip);
- the returned coefficient and SE, and their scale (log or identity);
- how the effect and consistency thresholds are transformed, and the rejection rule (`<=` or `<`);
- estimability: cell rules, convergence, warnings, and anything else that drops a candidate;
- the minimums: `d0.min`, `d1.min`, size (`nx <= n.min`), prevalence and redundancy;
- the consistency stage: whether `.consistency_glm_pieces` handles the measure, the fit it uses, its NULL conditions, the closed-form rate, and the fallback to splitting;
- the MR contributions: which form `.dfbeta_glm` (or anything else) gives for the measure, and sigma_D.

If the native code has **no** MR contribution form for a measure, say so plainly. That measure then cannot get an exact replay without a method change, and it goes to S0.5 as a proposal, not as work.

**S0.3 DINA and GRF on a binary outcome.** For each of the two routes and each of OR, RR and RD, run `mr_exp_forestsearch_ci()` on a small binary dataset. Record whether it runs, and whether the result is complete: unadjusted, simultaneous via `fs_ff_simultaneous`, MR-IJ normal, MR-SE calibrated, and the complement. Where a run fails or a result is wrong, give the `path:line` and the cause, the fix it needs, the fix's classification (rule 3), and whether the fix touches a CRAN function (and so needs a renamed copy).

**S0.4 What the rev2 analyses call.** Find the local clone of fs-post-selection (expected beside this repository under `~/Documents/GitHub/`) and read it **through git only**, at its `HEAD`; record its path and SHA. List every forestsearch function, argument and result element used by:

- `manuscript_rev2/analyses/gbsg_table3_S7_S9_2026-12-07_v01/gbsg_simulation_v03.qmd`;
- `manuscript_rev2/analyses/table4_gbsg_2026-12-08_v01/table4_gbsg_v01.qmd`.

These two documents fix what the binary route must deliver. If the clone or either file cannot be found, record that and go on with the other items.

**S0.5 Records the gates will use.** Locate:

- the 7–8 Dec replay-correction task and its report (the assertion-based checks against the native search), as the template for G1.2;
- whether the development library `~/R/fs-mr-dev/` exists, which commit it was built from if that is recorded, and the command that builds it;
- whether build `44a7c2c4` is in this repository's history.

**S0.6 Proposed Stage 1 scope.** One table, one row per identifier (forest search, DINA, GRF) × measure (OR, RR, RD). Columns: status (*ready*, meaning behaviour change only / *proposal*, meaning a method change is needed, with its justification / *refuse*, with the reason); files to change or add; CRAN copies needed; test files; estimated test wall clock. Under the table, give the survival reference set that G1.1 will use (calls, data, seeds), and the binary cases G1.2 will use, including the edge cases: an empty cell, n0 or n1 < 3, a non-converged fit, and a candidate whose closed-form rate is NA so that the native search falls back to splitting.

**Stage 0 report.** `REPORT_forestsearch_binary_exact_route_stage0_v01.md`, written in the repository's report folder (`dev/reports/` unless the repository uses another), committed alone, and copied to `~/Downloads`. It starts with the S0.6 table and a short plain reading, followed by S0.1–S0.5 with `path:line` for every claim, the probe code and output, and the post-conditions:

| # | Post-condition |
|:--|:--|
| P0.1 | The only commits are the task copy and the report. Status clean. Nothing pushed |
| P0.2 | `git diff 3e0247c -- R inst tests NAMESPACE man DESCRIPTION` is empty |
| P0.3 | The probe wall clock is within rule 6 |

**Then stop.** Stage 1 starts only when Larry gives his go in a message that names this task and the approved rows of the S0.6 table.

## 5. Stage 1: the extension (only after Larry's go)

Scope: exactly the rows of the S0.6 table that Larry approves. Nothing else.

**Before any edit.** Run the survival reference set from S0.6 at the start ref, and save its results to a scratch `.rds` outside the repository. Record that file's SHA-256 in the report.

**Work.**

- Add the binary route to the forest-search route of `mr_exp_forestsearch_ci()`, and to `mr_exp_forest_family` / `mr_exp_forest_observed`, for the approved measures. The replay follows S0.2 criterion by criterion.
- Make the approved DINA and GRF rows work, by the fixes S0.3 named.
- Replace the binary-refusal test (`tests/testthat/test-mr-exp-forest-exact.R:476-477`) with tests of the new route. Add refusal tests for whatever is still refused.
- New tests go in new files, for example `tests/testthat/test-mr-exp-binary-exact.R` and `tests/testthat/test-mr-exp-binary-dina-grf.R`, plus the edit to the refusal test.

**Gates (stop on failure).**

| # | Gate |
|:--|:--|
| G1.1 | **Survival unchanged.** The survival reference set rerun after the change agrees with the saved results. Identical: selected rule, family membership, admission sets, counts and flags. All numbers equal within `tolerance = 1e-8` |
| G1.2 | **Binary replay is exact**, for each approved measure on the G1.2 cases. At every screening stage (estimability, minimums, size, prevalence, redundancy, effect threshold, consistency), the replay's candidate set equals the native `forestsearch()` search's set. The selected subgroup is identical. Per-candidate estimates, SEs and closed-form rates agree within `1e-8`. The splitting fallback is exercised and agrees. The checks follow the 7–8 Dec template from S0.5 |
| G1.3 | **Results complete.** For each approved row, the result contains the unadjusted, simultaneous (`fs_ff_simultaneous`), MR-IJ normal and MR-SE calibrated limits, for the subgroup and its complement |
| G1.4 | **Refusals.** The old binary-refusal test is gone. Every combination still refused is refused with a clear message and has a test |
| G1.5 | **No CRAN function modified.** `git diff --name-only 3e0247c` lists no `R/` file that exists at `v0.5.0` (`git ls-tree -r --name-only v0.5.0 R/`). `NAMESPACE` and `man/` change only by `devtools::document()`. `DESCRIPTION` is unchanged |
| G1.6 | **Tests green.** This task's own test files, plus `test-mr-exp-forest-exact.R`, pass with `load_all()` + `test_file()`, within rule 6's wall clock. Nothing else is run |

**Commits (local, never pushed).** The code and tests in one commit, with a message that names the classification. Then the Stage 1 report in a commit of its own.

**Stage 1 report.** `REPORT_forestsearch_binary_exact_route_stage1_v01.md`, in the report folder, copied to `~/Downloads`. It contains:

1. the code commit, and the exact command that rebuilds the development library used by the fs-post-selection analyses from it (**not run**);
2. the exact call for a binary outcome: its arguments, one worked call per approved measure on ACTG175 (arm 1 against arm 3, `y_neg`, `adverse_outcome = TRUE`, the A2 forest-search settings), and what the result contains: unadjusted, simultaneous via `fs_ff_simultaneous`, MR-IJ normal, MR-SE calibrated, and the complement;
3. what is still refused, and why;
4. gates G1.1–G1.6 with their evidence, the change classification per file, and the wall clock.
