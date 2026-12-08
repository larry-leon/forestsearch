# TASK: fix the forest-search route inside `mr_exp_forestsearch_ci()` (v03)

| | |
|:--|:--|
| Date | Mon 7 Dec 2026 |
| **Session must already be in** | **`/home/larryleon/Documents/GitHub/forestsearch`**. If it is not, stop and say so. Do not change directory or start another session |
| Repository | forestsearch, branch `experimental/mr-development` |
| Starting point | HEAD `662df03f` (v02 Phase 1), as recorded in `~/Downloads/STATUS_fs_exact_forest_replay_v02_stopped.md` |
| Supersedes | `TASK_fs_exact_forest_replay_v02.md` (stopped by Larry after Phase 1) and v01 (never run). Do not resume either |
| Follows | `REPORT_fs_exact_replay_poc_v01.md`: every gate passed on Cases 1, 2 and 2b |
| Approved by | Larry, by sending this task's kickoff |

## Inputs

- `~/Downloads/TASK_fs_exact_forest_replay_v03.md` (this file)
- `~/Downloads/STATUS_fs_exact_forest_replay_v02_stopped.md` (your own stop note)

## Larry's decisions behind this task

1. **Keep `mr_exp_forestsearch_ci()`.** Its DINA and GRF routes stay exactly as they are. v02 removed them on a misreading of Larry's words, so v02's Phase 1 is reverted.
2. **Fix the forest-search route inside the function.** No separate forest-search entry point.
3. The replay follows the native search's algorithm entirely, with no shortcuts. Every native step is applied exactly, or the setting is refused with an error that names it.
4. Standard errors are held at their observed values during perturbation, as the manuscript theory states. No new method.
5. Candidates supplied by LASSO or GRF **inside the forest-search identifier** (`use_lasso`, `use_grf`) do not form a fixed family. That route refuses them. This says nothing about DINA or GRF as identifiers.
6. Code in the released package (tag `v0.5.0`) is not modified. Code created on this branch may be revised.

## What changes under `R/` and `inst/`

| Kind | What |
|:--|:--|
| **Reverts** | v02 Phase 1 (`662df03f`). The package code returns to its `d7273caf` state |
| **Changes the method, as Larry directed** | The forest-search route of `mr_exp_forestsearch_ci()`: its candidate family and its replay rule become the native search's own, step for step. It no longer uses the released `forestsearch()` MR option for anything |
| **Removes experimental code** | Code that served only the old forest-search route and that nothing else uses (Phase 2d) |
| **Unchanged** | The DINA and GRF routes, with results identical to the `d7273caf` build. `R/fs_mr_fixed_family.R`, byte-identical to `d7273caf`. Every file that exists in tag `v0.5.0`. The released `forestsearch()` MR option keeps its size-only family; that is Larry's later decision |

## Why

- The released `forestsearch()` builds its MR candidate family by size alone (Section 9B). The native search also applies prevalence, redundancy, event minima and a strict size rule.
- For forest search, `mr_exp_forestsearch_ci()` takes that family and that option's MR results, so its replay ranges over candidates the search could never select.
- The proof of concept showed that the design below reproduces the native search exactly on the GBSG data and on a pilot trial where the current route fails.

## Rules

1. **Verify from the current source, not from this document.** Where the source is more specific than this document, follow the source and record it in the report. Stop only if following the source would need something this task does not authorize.
2. **Use the native search's own inputs and functions.**
   - Capture the inputs of the native calls; do not rebuild them.
   - No `trace()` and nothing else that alters the package namespace. Use the scoped-copy technique already in `inst/mr-exp/mr_exp_native_reference.R` and in the proof-of-concept script.
   - Results must not depend on the worker count.
3. **No silent skipping.** Every native step is either applied exactly or its setting is refused.
4. **A replay mismatch is an error, never an "unavailable" row.** The function today turns calibration errors into unavailable rows. Keep that only for genuine numerical unavailability, such as too few retained draws. Never use it for a failed alignment check or assertion.
5. **Gates are stop-on-failure.** On a failure, report exactly what disagreed and stop. **Do not weaken an assertion, a test or a tolerance to pass a gate.**
6. Verify against builds **installed into temporary libraries**, not `load_all()`. `~/R/fs-mr-dev/d7273caf1919` is the read-only reference build.
7. `R CMD build` must succeed **on the working tree itself**. After the revert, the `development_experimental/mr_exp/` symlinks resolve again, so do not delete any module file they point to.
8. Do not edit `CLAUDE.md`, `AGENTS.md`, or existing files under `dev/` or `development_experimental/`. They are records.
9. Commit locally; **never push**. Save the report in the new folder **and copy it to `~/Downloads`**. Change nothing in fs-post-selection; its pool files may be read.

## Phase 0: setup

1. Confirm that `pwd` and `git rev-parse --show-toplevel` are both `/home/larryleon/Documents/GitHub/forestsearch`.
2. Confirm that the branch is `experimental/mr-development` and HEAD is `662df03f`. `git status --porcelain` must show only the untracked `development_experimental/exact_forest_replay_2026-12-07/`.
3. Confirm that `~/R/fs-mr-dev/d7273caf1919` records `RemoteSha` `d7273caf…`.
4. Copy this file into `dev/tasks/` and commit it alone.

**Gate G0:** any check fails → stop.

## Phase 1: revert v02 and keep its record

1. Run `git revert --no-edit 662df03f`. If it does not apply cleanly, stop.
2. Copy `~/Downloads/STATUS_fs_exact_forest_replay_v02_stopped.md` into `development_experimental/exact_forest_replay_2026-12-07/`. Commit that folder as it is, as the record of v02's Phase 1 and Gate G1.
3. Build the working tree with `R CMD build`, install it into a temporary library, and load it.

**Gate G1:**
- `git diff --name-status 814a82d7 HEAD` lists only the v03 task copy and that record folder;
- `R CMD build` on the working tree succeeds;
- the installed build has `mr_exp_forestsearch_ci()` and loads.

Any of these fails → stop.

## Phase 2: fix the forest-search route

### 2a. What the route does

When `subgroup_method = "consistency"`:

1. **Native search.** Run `forestsearch()`, unchanged, with `mr_inference = FALSE`. The released MR option is not used for anything on this route.
2. **Replay family, held fixed.**
   - Capture the inputs of the native call to `search_combinations_parallel()`.
   - **Alignment check:** the captured outcome, event and treatment vectors must equal the analysis data's columns, in the same row order.
   - Evaluate every enumerated combination with the native `get_covs_in()` and `evaluate_combination_with_status()`, changing only `disable_effect_floor = TRUE`. The family is the status-7 combinations, in enumeration order.
   - Apply the fixed native filters exactly as the consistency stage does: `m1.threshold` when finite, and the `N.x < 10` rule. If one of them cannot act under the settings in use, say so in the report.
3. **Fit.** Fit the family and its induced complements with the package's fixed-family fitter, `fs_ff_fit()`. The engine's own fitter is acceptable if it is identical.
   - If any family coordinate has a non-finite coefficient or scale, stop. The native search would fall back to random splitting for it, which the replay cannot reproduce.
   - The fitted coefficients must equal the search's log hazard ratios to 1e-8.
4. **Replay rule** at each perturbed state, applying the native steps in the native order to the perturbed coefficients, with the standard errors held at their observed values:

   | Step | Rule |
   |:--|:--|
   | Effect screen | Hazard ratio strictly above `hr.threshold` |
   | Near-duplicate removal | Exactly as the native `remove_near_duplicate_subgroups()` does it, on the native key and in the native row order at that step, at every state. At a perturbed state, the hazard ratio and its limits are the observed values multiplied by `exp(b − b_observed)` |
   | Consistency | The rounded closed form `round(max(0, 2 * pnorm((b − log(hr.consistency)) / se) − 1), pconsistency.digits) >= pconsistency.threshold`. Its threshold form, using `.fs_pcons_eff()`, is allowed |
   | Final pick | As the native `sort_subgroups(…, sg_focus = "maxeffCons")` resolves it, ties included |

   - A non-finite coefficient or scale is never admitted.
   - The selector is applied to about 500,000 states per analysis, so it must be vectorized. Report its time per call.
   - It must be sendable to parallel workers without carrying the data or the fit.
   - Reuse the compiled scanner only if it reproduces this whole rule.
5. **Assertions.** A failure stops with a classed error (for example `mr_exp_forest_mismatch`) that says what disagreed.
   - **Assertion A.** With status 7 and `hr <= hr.threshold` recoded as status 6:
     - the eight counts from `n_evaluated` to `n_passed_hr` equal the native `find.grps$filter_counts`;
     - the effect-screen survivors are exactly the rows of the native `hr.subgroups`: the same candidates, identical `n`, `E` and `d1`, and the hazard ratio and its limits equal to 1e-12 relative.
   - **Assertion B, at zero perturbation.**
     - The admitted candidates are exactly the native passers (`grp.consistency$out_sg$result`), matched through the native candidate identifier. If no identifier allows a row-level match, match on membership and say so.
     - For every native passer, the rounded consistency value equals the native one.
     - The selected membership equals the native winner's (`grp.consistency$sg.harm.id`).
     - When the native search identifies nothing, nothing is admitted.
6. **MR.** Compute every interval row from this family with the package's two-level engine: the same calculation code the `fs_ff_*` functions use, which the proof of concept verified. This covers:
   - Unadjusted;
   - MR-IJ normal;
   - MR-IJ calibrated;
   - MR-SE calibrated.

### 2b. Supported settings on this route

Anything else stops with an error that names the setting. Judge each setting on the value the native stages actually receive, not only on the argument supplied.

| Setting | Required value |
|:--|:--|
| `sg_focus` | `"maxeffCons"` |
| `consistency_method` | `"resample"` |
| Outcome | Survival, hazard ratio (the Cox route) |
| `use_lasso`, `use_grf`, `use_dina` | All FALSE, and no cuts supplied from a GRF or DINA fit: candidates must come from the covariates alone |
| `max_subgroups_search` | `Inf` |
| `stop_threshold` | `NULL`. It defaults to `pconsistency.threshold`, so the error must tell the user to pass `stop_threshold = NULL` |
| `adjust_covariates` | `NULL` |
| `mr_inference_args` | Only what this route implements: Gaussian multipliers, the observed draw count, the seed, and `include_complement = TRUE`. Refuse anything else by name |
| A saved `forestsearch` fit | Refused, as today: the route needs new data |

### 2c. Interface and output

- **Signature.** The signature does not change. The `calibration` controls (`outer_draws`, `inner_draws`, `seed`, `observed_bank`, `star`, `inner`, `keep_winners`) and `parallel_args` keep their meaning.
- **Observed bank.**
  - When `calibration$observed_bank` is supplied, it is used.
  - Otherwise, generate the bank the released MR option would have drawn for the same call: the same generator, seed rule and draw count. Document this, and report how it was confirmed.
- **Output.**
  - The return value keeps its class and structure, so `summary()`, `print()` and `fs_ff_simultaneous(result, star)` work on forest results.
  - Interval rows keep their method labels and columns. Their `source` field says they come from the exact replay family.
  - Add the family's diagnosis: counts of all enumerated combinations by native status, and the size of the size-only family, for the record.
- **Documentation.** Update the documentation of `mr_exp_forestsearch_ci()`, including any forest-search example, to describe the route as it now works.

### 2d. Remove what served only the old forest route

- List the experimental code that served only the old forest route and that nothing else uses after the fix. Examples are the capture of the released MR option's frame for forest search, the old forest floors and selector, the old forest family builders, and the compiled scanner if the new selector does not use it.
- Remove it.
- Keep everything the DINA and GRF routes, the precision workflow and the `fs_ff_*` functions use.
- Edit module files rather than deleting a file a symlink points to.
- If the change alters the source identity that the DINA and GRF precision workflow records, report the effect. Do not edit `inst/mr-exp/source-identity.csv` to hide it.

### 2e. Existing tests

`tests/testthat/test-mr-exp-forest-newdata.R` tests the old forest route. Update it to the new behaviour, and report every changed expectation with the reason.

### Gate G2

| Item | Must hold |
|:--|:--|
| G2.1 fixed-family code untouched | `git diff d7273caf -- R/fs_mr_fixed_family.R` is empty. The 12 engine functions the `fs_ff_*` functions call are `identical()` in formals and body to `d7273caf`: rerun the committed `g1_identity.R`, adapted only so it reads the engine from the new build. Rerun the committed `g1_results.R` against the reference and new builds: every fixture `identical()` |
| G2.2 DINA and GRF untouched | For DINA and GRF, run new-data analyses with fixed seeds and small banks (at least 500 / 50 / 50 draws) on both builds, using the Table 4 settings in `development_experimental/learner_ci_2026-12-03/three_method_installed_ci/examples.R`. Also run one saved-fit call per identifier. Results must be `identical()`, except function objects and fields that record process IDs, timings or source hashes. List every field excluded |
| G2.3 released files untouched | `git diff --name-status v0.5.0 HEAD -- R src inst` shows no modified or deleted file |
| G2.4 GBSG, Table 4 forest settings | The family has 1,410 candidates; the winner is `{er <= 0} & {size <= 35}` with 61 subjects; Assertions A and B pass; all six procedures are available for both targets, Simultaneous and MR-simultaneous through `fs_ff_simultaneous(result, star)` |

Any item fails → stop. Otherwise commit Phase 2 locally.

## Phase 3: tests in the package (`tests/testthat/`)

Add tests with `skip_on_cran()`. They cover:

1. **Selector.**
   - Strict effect screen at `log(hr.threshold)`.
   - Inclusive consistency floor.
   - Ties resolved as `sort_subgroups()` resolves them.
   - None admitted gives `NA`; a non-finite value is never admitted.
   - On random states, agreement with the literal pipeline (below).
2. **Near-duplicate removal,** on constructed families that make the step act. Each case is checked against the literal pipeline. The expected outcome comes from the native code, not from this document.
3. **Family boundaries,** on small constructed survival data:
   - size exactly `n.min` (omitted) and `n.min + 1`;
   - events in one arm exactly `d0.min` (kept) and `d0.min − 1` (omitted);
   - a second condition that removes exactly `rmin` subjects (omitted) and `rmin + 1`;
   - a condition with prevalence below `minp` (omitted).
4. **GBSG, Table 4 forest settings:** as in G2.4, with small banks.
5. **`m1.threshold`:** with a finite value on the GBSG data, both assertions pass and the family shrinks as the native filter implies.
6. **Refusals:** each unsupported setting in 2b gives an error that names it.
7. **DINA and GRF:** one small seeded example each, pinned to the reference build's values.

**The literal pipeline.** At a state, build the perturbed table and apply the native functions themselves, in the native order:
- the strict effect screen;
- `remove_near_duplicate_subgroups()`;
- the literal rounded consistency rule;
- `sort_subgroups(…, sg_focus = "maxeffCons")`.

The selector must return the same candidate.

Commit Phase 3 locally.

## Phase 4: verification script

Write `development_experimental/forest_ci_fix_2026-12-07/verify.R` and run it against the build of the Phase 3 commit, installed into a temporary library.

| Check | Must hold |
|:--|:--|
| V1 proof-of-concept regression | Through `mr_exp_forestsearch_ci()`, with the proof of concept's banks (5,000 / 1,000 / 500): on the GBSG data, and on trial h15 20941 at thresholds 1 / 1, the six procedures for both targets equal the proof of concept's exact-route values to 1e-8, or to the precision its CSV files store if that is coarser. If a value differs, find the states at which the two selectors differ and the native step responsible. A difference fully explained by near-duplicate removal or the strict effect screen is reported with its size and is not a failure. Any other difference is a failure |
| V2 pilot failures | The seven pilot trials that stopped, at thresholds 1 / 1 (table below): the function runs without error, calibration runs, and it selects the rule the pilot recorded. For each, record which candidate the size-only family would have selected at zero perturbation, and its native status |
| V3 breadth | Trials 10001–10200 (h10) and 20001–20200 (h15), each at thresholds 1 / 1 and 0.90 / 0.80: 800 analyses of the family and assertion stage, without calibration. All 800 complete without error. In each identified trial, the selector and the literal pipeline agree at zero perturbation and at 1,000 perturbed states `beta + crossprod(Psi, xi)` from a seeded Gaussian bank. Count the states at which near-duplicate removal acted, and those at which it changed the winner |
| V4 end to end | For the first 20 identified trials per setting at 0.90 / 0.80, through `mr_exp_forestsearch_ci()` with banks 5,000 / 1,000 / 500: all six procedures are available for both targets, or each gap is listed with its reason |
| V5 regression | G2.1 and G2.2 again, on this build |
| V6 file scope | G2.3 again. List every file added, modified and deleted since `d7273caf` |
| V7 build and tests | `R CMD build` on the working tree and installation succeed. The new and updated tests pass. Run the package's test suite and `R CMD check` (no manual; vignettes not rebuilt). An error is a failure. List every warning and note, and say for each whether it comes from a file this task touched |

**The seven pilot trials (V2).** Rule, size, and control-arm / treated-arm events, as the pilot recorded them:

| Setting | ID | Rule | Size | Events |
|:--|:--|:--|--:|:--|
| h10 | 10970 | `{age <= 53} & {grade3}` | 67 | 15 / 24 |
| h10 | 10971 | `{age <= 46} & {size <= 26}` | 72 | 19 / 24 |
| h10 | 10993 | `{pgr <= 38} & {size <= 20}` | 65 | 13 / 21 |
| h15 | 20941 | `{er <= 8} & !{meno}` | 65 | 18 / 27 |
| h15 | 20947 | `{er <= 13} & !{pgr <= 3}` | 90 | 25 / 26 |
| h15 | 20957 | `{pgr <= 78} & {nodes <= 1}` | 85 | 10 / 23 |
| h15 | 20995 | `{pgr <= 15} & !{meno}` | 76 | 20 / 34 |

**Data and settings for V1–V4.**
- Take the GBSG data preparation, the forest options, the trial generation and the bank construction from the proof-of-concept script, unchanged.
- Trials are generated by `simulate_from_dgm(dgm, n = 500, analysis_time = 84, cens_adjust = log(1.5), seed = 2026120700L + id)` under L'Ecuyer-CMRG. Add `grade3 = as.integer(grade == 3)`, and use `seedit = 1026120700L + id`.
- Pass `stop_threshold = NULL` explicitly.
- Read the pools `h10_dgm_v01.rds` and `h15_dgm_v01.rds` from `/home/larryleon/Documents/GitHub/fs-post-selection/manuscript_rev2/analyses/gbsg_table3_S7_S9_2026-12-07_v01/results/pools/` if present (read-only). Otherwise build them as the proof-of-concept task describes, with `target_hr_harm` 1.0 for h10 and 1.5 for h15.

**Compute.**

| Run | Size | Workers | Expected wall-clock |
|:--|:--|:--|:--|
| G2.1, G2.2 and V5 | Two builds each time | 1, plus 2 where the scripts test parallel calibration | A few minutes each |
| V3 | 800 analyses, about 20 s each, plus the literal checks | Up to 60 | About 15 minutes |
| V4 | 40 analyses, about 1 minute each | Up to 40 | A few minutes |
| V7 | The package's test suite and one `R CMD check` | As the package sets | Report the time |

**Gate G4:** any of V1–V7 fails → stop and report.

## Phase 5: install, report, commit

1. Install the Phase 3 commit into a new library, `~/R/fs-mr-dev/<first 12 characters of that commit>`, made the same way as `~/R/fs-mr-dev/d7273caf1919`. Leave the existing library untouched.
2. Write `REPORT_fs_exact_forest_replay_v01.md` in `development_experimental/forest_ci_fix_2026-12-07/`, containing:
   - **Outcome first:** G0, G1, G2.1–G2.4, the Phase 3 tests and V1–V7 as PASS or FAIL.
   - **What changed:** the revert; the files added, modified and removed since `d7273caf`; the Phase 2d inventory of removed code; every changed test expectation.
   - **The route as it now works:** the observed-bank default and how it was confirmed; the output fields and row sources; the effect on the precision workflow's source identity.
   - **Coverage of the native algorithm.** One row per native step, saying whether it is applied exactly or its setting is refused, and where in the code. The steps:
     - enumeration;
     - variance;
     - prevalence;
     - redundancy;
     - event minima;
     - size;
     - fit;
     - effect screen;
     - `m1.threshold`;
     - near-duplicate removal;
     - preview sort and cap;
     - the `N.x < 10` rule;
     - consistency;
     - `stop_threshold`;
     - final sort and pick.
   - **V2 table:** for the seven pilot trials, the criterion behind each earlier failure.
   - **V3 summary** by setting and threshold pair:
     - trials;
     - trials identified;
     - family sizes;
     - how many candidates the size-only family would have added, by criterion;
     - states at which near-duplicate removal acted, and at which it changed the winner;
     - disagreements with the literal pipeline (must be zero).
   - **Timings** per call, for planning the GBSG run.
   - **The new library:** its path and commit.
   - **Anything not covered.**
3. **Copy the report to `~/Downloads/REPORT_fs_exact_forest_replay_v01.md`.**
4. Commit the verification folder and report locally. Do not push.

## Dispositions

**Authorized:**
- the `dev/tasks/` copy;
- `git revert` of `662df03f`;
- committing the v02 record folder with the stop note;
- changing the forest-search route of `mr_exp_forestsearch_ci()` as specified, inside its files in `R/` and `inst/mr-exp/`;
- removing experimental code that served only the old forest route, as Phase 2d allows;
- updating its documentation, `NAMESPACE`, man pages and `DESCRIPTION` as the change requires;
- updating `tests/testthat/test-mr-exp-forest-newdata.R` and adding the new tests;
- the verification folder, scripts and outputs;
- the G2, V3, V4, V5 and V7 runs, at up to 60 workers;
- building into temporary libraries, and reading `~/R/fs-mr-dev/d7273caf1919`;
- installing the Phase 3 commit into a new directory under `~/R/fs-mr-dev/`;
- reading the fs-post-selection pool files;
- local commits;
- copying the report to `~/Downloads`.

**Not authorized:**
- any change to a file that exists in tag `v0.5.0`;
- any change to `R/fs_mr_fixed_family.R`, or to the 12 engine functions the `fs_ff_*` functions call;
- any change in the results of the DINA or GRF routes;
- a separate forest-search entry point;
- deleting a module file that a `development_experimental/mr_exp/` symlink points to;
- editing `inst/mr-exp/source-identity.csv`;
- editing `CLAUDE.md`, `AGENTS.md`, or existing files under `dev/` or `development_experimental/`;
- weakening an assertion, a test or a tolerance;
- changes in fs-post-selection;
- changing or deleting `~/R/fs-mr-dev/d7273caf1919`;
- any other simulation;
- pushing.
