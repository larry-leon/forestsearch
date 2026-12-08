# TASK: remove `mr_exp_forestsearch_ci()` and implement the exact forest-search replay (v02)

| | |
|:--|:--|
| Date | Mon 7 Dec 2026 |
| **Session must already be in** | **`/home/larryleon/Documents/GitHub/forestsearch`**. If it is not, stop and say so. Do not change directory or start another session |
| Repository | forestsearch, branch `experimental/mr-development` |
| Base | The current HEAD: `d7273caf` plus the proof-of-concept commits (task copy `79e53168` and the folder `development_experimental/exact_replay_poc_2026-12-07/`) |
| Supersedes | `TASK_fs_exact_forest_replay_v01.md`, which was never run. Do not run it |
| Follows | `REPORT_fs_exact_replay_poc_v01.md`: every gate passed on Cases 1, 2 and 2b |
| Approved by | Larry, by sending this task's kickoff |

## Input

`~/Downloads/TASK_fs_exact_forest_replay_v02.md` (this file).

## Larry's decisions behind this task

1. The replay follows the native search's algorithm entirely, with no shortcuts. Every native step is applied exactly, or the setting is refused with a clear error.
2. Standard errors are held at their observed values during perturbation, as the manuscript theory states. No new method.
3. MR applies only to fixed candidate families that do not come from a model-based identifier (LASSO, GRF, DINA).
4. `mr_exp_forestsearch_ci()` is flawed and is **removed**, not kept as a stub. It was created on this branch and is in no release.
5. Code in the released package (tag `v0.5.0`) is not modified. Code created on this branch may be revised or removed.

## What changes under `R/`

| Kind | What |
|:--|:--|
| **Removes experimental code** | `mr_exp_forestsearch_ci()` and everything that exists only to serve it (Phase 1). This removes the experimental calibrated intervals for forest search, DINA and GRF |
| **Moves code** | The 12 calculation functions that the fixed-family functions call move from `inst/mr-exp/` into a new internal file, `R/fs_ff_engine.R`. Formals and bodies stay identical, with one named exception |
| **Changes experimental code** | `R/fs_mr_fixed_family.R` calls those functions directly instead of through the removed function's environment, and `fs_ff_simultaneous()` loses the input type that no longer exists. Results must be bit-identical to the `d7273caf` build |
| **New code** | `R/fs_mr_forest_family.R`: `fs_ff_forest_family()` and `fs_ff_selector_forest()` |
| **Changes the method** | Only as Larry directed: the forest-search replay family becomes the candidates the native search itself found eligible, and the replay rule becomes the native rule, step for step |
| **Released code (tag `v0.5.0`)** | **Unchanged.** No file that exists in tag `v0.5.0` may be modified. That includes `forestsearch()` and its Section 9B. Its own `mr_inference` option keeps the size-only family; that is Larry's later decision |

## Why

- The released `forestsearch()` builds its MR candidate family by size alone (Section 9B). The native search also applies prevalence, redundancy, event minima and a strict size rule. `mr_exp_forestsearch_ci()` inherits that family for forest search, so its replay ranges over candidates the search could never select.
- The proof of concept showed that the design below reproduces the native search exactly on the GBSG data and on a pilot trial where the current route fails.
- The fixed-family functions `fs_ff_*` (Tables 1 and 2 of the manuscript) are sound. They reach their calculation code through the environment of `mr_exp_forestsearch_ci()`, so that code needs its own home before the function can go.

## Rules

1. **Verify from the current source, not from this document.** Where the source is more specific than this document, follow the source and record it in the report. Stop only if following the source would need something this task does not authorize.
2. **Use the native search's own inputs and functions.**
   - Capture the inputs of the native call; do not rebuild them.
   - No `trace()` and nothing else that alters the package namespace. The proof-of-concept script already captures these inputs with scoped function copies; use that technique.
   - Results must not depend on the worker count.
3. **No silent skipping.** Every native step is either applied exactly or its setting is refused.
4. **Gates are stop-on-failure.** On a failure, report exactly what disagreed and stop. **Do not weaken an assertion, a test or a tolerance to pass a gate.**
5. Verify against the package **built and installed into a temporary library**, not `load_all()`. `~/R/fs-mr-dev/d7273caf1919` is used read-only as the reference build.
6. Do not edit `CLAUDE.md`, `AGENTS.md`, or anything under `dev/` or `development_experimental/` except the task copy and this task's new folder. Those are records.
7. Commit locally; **never push**. Save the report in the new folder **and copy it to `~/Downloads`**. Change nothing in fs-post-selection; its pool files may be read.

## Phase 0: setup

1. Confirm that `pwd` and `git rev-parse --show-toplevel` are both `/home/larryleon/Documents/GitHub/forestsearch`.
2. Confirm the branch is `experimental/mr-development`, `d7273caf` is an ancestor of HEAD, the proof-of-concept folder is committed, and `git status --porcelain --untracked-files=no` is empty. Record HEAD. Leave untracked files untouched.
3. Confirm `~/R/fs-mr-dev/d7273caf1919` exists and its `DESCRIPTION` records `RemoteSha` `d7273caf…`. If it does not, build `d7273caf` from `git archive` into a temporary library and use that as the reference build. Do not change the checkout to do so.
4. Copy this file into `dev/tasks/` and commit it alone.

**Gate G0:** any check fails → stop.

## Phase 1: remove the function, keep the calculation code

### 1a. Inventory

List every file under `R/`, `inst/`, `src/`, `tests/`, `vignettes/` and `man/`, plus `NAMESPACE`, `DESCRIPTION`, `_pkgdown.yml` and the README files, that defines or references a name to be removed. Compare with the two tables below, which come from a reading of `d7273caf`.

**Remove:**

| File | What it is |
|:--|:--|
| `R/mr_exp_forestsearch_ci.R` | The function. It also loads the six `inst/mr-exp/` modules into its own environment |
| `R/mr_exp_api_docs.R` | Its documentation, shared with `mr_exp_application_precision()` and `mr_exp_assess_interval()` |
| `R/mr_exp_application_chain.R`, `R/mr_exp_application_precision.R` | The DINA and GRF bank-precision workflow. It works only through the removed function's environment |
| `R/mr_exp_summary.R` | `mr_exp_summary()` and the summary and print methods for the removed function's results |
| `R/mr_exp_engine_resources.R` | Locates `inst/mr-exp/` and fingerprints it |
| `R/mr_exp_forest_worker.R` | The `useDynLib` directive and a helper with no caller |
| `inst/mr-exp/` | Six `.R` modules and `source-identity.csv`. Delete after step 1b |
| `src/mr_exp_forest_winners.c` | Compiled scan used only by the old forest selector. The package returns to having no compiled code, as in `v0.5.0` |
| `tests/testthat/test-mr-exp-forest-newdata.R` | Tests the removed function |
| Generated | `man/mr_exp_forestsearch_ci.Rd`, `man/mr_exp_summary.Rd`; the `NAMESPACE` exports, S3 methods and `useDynLib` line; `digest` in `DESCRIPTION` if nothing else uses it |

**Keep, by moving (12 functions):**

| Current module in `inst/mr-exp/` | Functions |
|:--|:--|
| `mr_exp_mr_calibration.R` | `mr_exp_mr_calibration_validate_bank`, `mr_exp_mr_calibration_quantile` |
| `mr_exp_blocked_calibration.R` | All nine: `mr_exp_block_ij`, `mr_exp_replay_coordinates`, `mr_exp_replay_select`, `mr_exp_calibration_bank`, `mr_exp_dispatch_calibration`, `mr_exp_calibration_parents`, `mr_exp_ordinary_roots`, `mr_exp_ordinary_quantiles`, `mr_exp_ordinary_limits` |
| `mr_exp_forest_identifier.R` | `mr_exp_observed_replay_state` only |

How to treat differences from these tables:
- A kept function calls something outside the list that is not released code → keep that too, and report it.
- A file created on this branch references a removed name and is not listed → remove the reference if it only documents or tests the removed function, and report it.
- A file that exists in tag `v0.5.0` references a removed name → **stop**.

### 1b. Move the calculation code

1. Create `R/fs_ff_engine.R` holding the 12 functions as internal functions, not exported.
2. **Formals and bodies must be identical to `d7273caf`.** Do not rename, reformat or refactor them. Keeping the current names is deliberate: it lets Gate G1 prove identity. Renaming is cosmetic and is not part of this task.
3. **One permitted change.** In `mr_exp_dispatch_calibration()`, the worker finds the parent calculation through `environment(forestsearch::mr_exp_forestsearch_ci)$mr_exp_calibration_parents`. Replace that lookup with `mr_exp_calibration_parents` taken from the forestsearch namespace (for example `utils::getFromNamespace()`).
4. If the build needs imports for unqualified calls in those bodies (for example `setNames`), add `@importFrom` tags. Do not edit the bodies to do it.

### 1c. Edit `R/fs_mr_fixed_family.R`

1. Remove `.fs_ff_engine()`. Call the engine functions directly.
2. `fs_ff_simultaneous()`: remove the branch for an `mr_exp_calibration` input and its documentation. `x` is a fit from `fs_ff_fit()`.
3. Update the header comment and any documentation line that names the removed function or `inst/mr-exp/`.
4. Nothing else. The signatures of the eight exported `fs_ff_*` functions do not change.

### 1d. Delete, regenerate, build

1. Delete the files in the "Remove" table.
2. Regenerate `NAMESPACE` and `man/` with roxygen. If roxygen changes a man page that exists in tag `v0.5.0`, revert that change and report it.
3. Build and install into a temporary library.

### Gate G1: the fixed-family functions give the same results as before

This gate protects the Table 1 and Table 2 results. **Phase 2 does not start unless every item passes.**

| Item | Must hold |
|:--|:--|
| G1.1 function identity | For each of the 12 functions, formals and body in the new build are `identical()` to those from the `d7273caf` module files (`git show d7273caf:inst/mr-exp/<module>.R`, sourced into a scratch environment with `keep.source = FALSE`). The only difference allowed is the one line in `mr_exp_dispatch_calibration()`. Report a table, one row per function |
| G1.2 identical results | One script, run in two separate R processes: once with the reference build and once with the new build. Numerical libraries limited to one thread in both. Outputs are saved as `.rds` and compared with `identical()`. **No tolerance.** Coverage is listed below |
| G1.3 earlier checks | Run `development_experimental/fixed_family_api_2026-12-07/verify.R` against the new build without editing it. Checks C1–C7 must pass. C8 (that task's own file-scope check) and `smoke_ci_route.R` no longer apply. If one of C1–C7 cannot run because it calls a removed function, report the check and the line and treat it as not applicable. A check that runs and fails is a failure |
| G1.4 file scope | `git diff --name-status v0.5.0 HEAD -- R src inst` shows no modified or deleted file: every released file under those directories is untouched. `git diff --name-status <Base> HEAD` lists only files this task accounts for. In `NAMESPACE` and `DESCRIPTION`, the changed lines are exactly those the removal requires. List them |
| G1.5 nothing left over | No removed name appears under `R/`, `inst/`, `src/`, `tests/`, `vignettes/`, `man/` or in `NAMESPACE`. `src/` is gone and `NAMESPACE` has no `useDynLib`. The package builds, installs and loads |

**G1.2 coverage.** The script must exercise:
- all eight `fs_ff_*` functions;
- a survival family of at least 100 candidates on `survival::gbsg`, and simulated continuous and binary outcomes (the GLM routes);
- `fs_ff_selector_max()` and `fs_ff_selector_threshold()`;
- `include_complement` TRUE and FALSE;
- a family with at least one unavailable coordinate;
- banks of at least 2,000 / 200 / 200 draws (observed / first-level / inner) from fixed seeds;
- calibration run sequentially, and once with `parallel_args` on two workers. For the parallel case, drop the `parallel_dispatch` attribute before comparing, because it records process IDs. The parallel result must also equal the sequential one.

Compare every returned value except function objects.

Commit Phase 1 on its own, locally.

## Phase 2: the two new functions (`R/fs_mr_forest_family.R`)

### The method

1. **Native search:** `forestsearch()`, unchanged, with MR off.
2. **Replay family, held fixed:** the candidates the native search's own evaluation code finds eligible, with only the effect floor disabled. Eligibility depends only on memberships and observed events, so it does not change under perturbation.
3. **Replay rule at each perturbed state:** the native steps, in the native order, on the perturbed coefficients. Standard errors are held at their observed values.

   | Step | Rule |
   |:--|:--|
   | Effect screen | Hazard ratio strictly above `hr.threshold` |
   | `m1.threshold` | The native filter. It uses only observed data, so it is applied once, to the family |
   | Near-duplicate removal | Exactly as the native `remove_near_duplicate_subgroups()` does it, at every state |
   | Consistency | The rounded closed form, at or above `pconsistency.threshold` |
   | Final pick | Largest effect; ties as the native `sort_subgroups(…, sg_focus = "maxeffCons")` resolves them |

4. **MR:** the existing fixed-family functions: `fs_ff_fit()`, `fs_ff_observed()`, `fs_ff_calibrate()`, `fs_ff_simultaneous()`, `fs_ff_unadjusted()`.

Read the native code for the exact order, row order, columns and rounding:
- `R/subgroup_search.R`: `search_combinations_parallel()`, `get_covs_in()`, `evaluate_combination_with_status()`;
- `R/subgroup_consistency_main.R`: the `m1.threshold` filter, the call to `remove_near_duplicate_subgroups()`, the preview sort and cap, the evaluation, the final sort;
- `R/subgroup_consistency_helpers.R`: `remove_near_duplicate_subgroups()`, `sort_subgroups()`, the closed-form consistency rule and its rounding, and the `N.x < 10` rule;
- `R/consistency_resample.R`: the closed form.

### `fs_ff_selector_forest()`

It returns a selector with the same contract as `fs_ff_selector_threshold()`: a function of a G × B matrix of coefficient states that returns one index per column, or `NA` when nothing is admitted.

Suggested signature: `fs_ff_selector_forest(fit, family, hr.threshold, hr.consistency, pconsistency.threshold, pconsistency.digits = 2)`.
- `fit` is the `fs_ff_fit()` object on the eligible family. It supplies the observed coefficients and scales.
- `family` has one row per candidate, in family order, with the native search's own statistics for that candidate.

For one state `b`, with `d = b − b_observed`:

1. **Effect screen.** Keep candidate g when `b[g] > log(hr.threshold)`. The comparison is strict, as in the native search.
2. **Near-duplicate removal.** Among the candidates kept, in the row order the native code has at that step, remove each one whose native key equals the key of an earlier kept candidate.
   - The key is the native one. The package describes it as K, n, E, d1, m1, m0, the hazard ratio and its limits, compared after rounding to 0.001. Take the exact columns and rounding from the source.
   - At a perturbed state, the hazard ratio and its limits are the observed values multiplied by `exp(d[g])`. That is the perturbed coefficient with the observed standard error. At `d = 0` the key is the native table's own.
   - Only candidates that share the fixed part of the key with another candidate can ever be removed, so the step may be restricted to those.
3. **Consistency.** Keep candidate g when `round(max(0, 2 * pnorm((b[g] − log(hr.consistency)) / se[g]) − 1), pconsistency.digits) >= pconsistency.threshold`.
   - The threshold form is allowed: `b[g] >= log(hr.consistency) + z * se[g]`, with `z = qnorm((1 + p_eff) / 2)` and `p_eff` from the package's `.fs_pcons_eff()`. The proof of concept found the two forms equal on all 15,000 states it checked.
4. **Pick.** The largest remaining coefficient. Ties go as `sort_subgroups()` resolves them: fewer conditions, then enumeration order. Confirm that family order gives this; if it does not, order explicitly.
5. A non-finite coefficient or scale is never admitted.

Other requirements:
- The selector is applied to about 500,000 states per trial. It must be vectorized. Report its time per call.
- Like `fs_ff_selector_threshold()`, the returned function carries only the vectors it needs, in a small environment whose parent is `baseenv()`, so it can be sent to parallel workers.
- It also offers a way to return the admitted set at a state, for the assertions and tests. Its one-argument form is the selector.

**Reference for tests and verification: the literal pipeline.** At a state, build the perturbed table and apply, in the native order, the native functions themselves: `remove_near_duplicate_subgroups()`, the literal rounded consistency rule, and `sort_subgroups(…, sg_focus = "maxeffCons")`. The selector must return the same candidate.

### `fs_ff_forest_family(df.analysis, ...)`

`...` holds named `forestsearch()` options. The function forces `mr_inference = FALSE` in the native call.

**Supported settings.** Anything else stops with an error that names the setting. Judge each on the value the native stages actually receive, not only on the argument supplied.

| Setting | Required value |
|:--|:--|
| `subgroup_method` | `"consistency"` |
| `sg_focus` | `"maxeffCons"` |
| `consistency_method` | `"resample"` |
| Outcome | Survival, hazard ratio (the Cox route) |
| `use_lasso`, `use_grf`, `use_dina` | All FALSE, and no cuts supplied from a GRF or DINA fit. Candidates must come from the covariates alone |
| `max_subgroups_search` | `Inf` |
| `stop_threshold` | `NULL` |
| `adjust_covariates` | `NULL` |

**Steps:**

1. Run the native search and capture the inputs of its call to `search_combinations_parallel()`.

   **Alignment check:** the captured outcome, event and treatment vectors must equal the analysis data's columns, in the same row order. Otherwise stop.
2. Evaluate every enumerated combination with the native `get_covs_in()` and `evaluate_combination_with_status()`, changing only `disable_effect_floor = TRUE`. The eligible family is the status-7 combinations, in enumeration order.
3. Apply the fixed native filters to the family exactly as the native code does:
   - `m1.threshold`, when finite;
   - the `N.x < 10` rule of the consistency stage. If it cannot act under the settings in use, say so in the report.
4. **Assertion A.** With status 7 and `hr <= hr.threshold` recoded as status 6:
   - the eight counts from `n_evaluated` to `n_passed_hr` equal the native `find.grps$filter_counts`;
   - the effect-screen survivors are exactly the rows of the native `hr.subgroups`: the same candidates, identical `n`, `E` and `d1`, and the hazard ratio and its limits equal to 1e-12 relative.
5. Fit the family: `fs_ff_fit(data, candidates, spec, include_complement = TRUE, subject_id)`.
   - If any eligible subgroup coordinate has a non-finite coefficient or scale, stop. The native search would fall back to random splitting for it, which the replay cannot reproduce.
   - The fitted coefficients must equal the search's log hazard ratios to 1e-8. Otherwise stop.
6. Build the selector with `fs_ff_selector_forest()`.
7. **Assertion B, zero perturbation.**
   - The candidates the selector admits at the observed coefficients are exactly the native passers (`grp.consistency$out_sg$result`), matched through the native candidate identifier. If the native output carries no identifier that allows a row-level match, match on membership and say so in the report.
   - For every native passer, the literal rounded consistency value equals the native one.
   - The selected candidate's membership equals the native winner's (`grp.consistency$sg.harm.id`).
   - When the native search identifies nothing, the selector admits nothing.
8. A failed check or assertion stops with a classed error (for example `fs_ff_forest_mismatch`) that says what disagreed. No family is returned.

**Returns** a list with:
- `analysis`: the native `forestsearch` object;
- `fit`: the `fs_ff_fit` object on the eligible family, or `NULL` when the family is empty;
- `select`: the selector;
- `selected`: the selected index, or `NA`;
- `family`: one row per eligible candidate, with enumeration index, readable rule label, number of conditions, size, events by arm, hazard ratio and limits;
- `diagnosis`: counts of all enumerated combinations by native status, and the size of the size-only family, for the record;
- `spec`, `settings` (the constants used) and `subject_id`.

**Intended use, in an analysis file:**

```r
fam <- fs_ff_forest_family(df.analysis = observed, <forest options>)
if (!is.na(fam$selected)) {
  obs   <- fs_ff_observed(fam$fit, fam$select, banks$observed)
  cal   <- fs_ff_calibrate(fam$fit, fam$select, banks$star, banks$inner, obs)
  sim   <- fs_ff_simultaneous(fam$fit, banks$star, obs, fam$selected)
  unadj <- fs_ff_unadjusted(fam$fit, fam$selected)
}
```

Document both functions. The documentation of `fs_ff_forest_family()` states what the family is, the replay rule, and the supported settings.

## Phase 3: tests in the package (`tests/testthat/`)

Add tests with `skip_on_cran()`. They cover:

1. **Selector.**
   - A coefficient exactly at `log(hr.threshold)` is not admitted; one just above is.
   - The consistency floor is inclusive.
   - The largest admitted coefficient wins; ties go to fewer conditions, then enumeration order.
   - None admitted gives `NA`; a non-finite value is never admitted.
   - On random states, it agrees with the literal pipeline.
2. **Near-duplicate removal,** on a constructed family. Each case must also match the literal pipeline:
   - two candidates with the same membership: the first is the one returned;
   - two candidates with different memberships whose keys coincide at a state: the later one is removed, and the earlier one is selected even when the later coefficient is larger;
   - the same pair at a state where the rounded values differ: both stay, and the larger wins.
3. **Family boundaries,** on small constructed survival data. These may exercise the family step directly on constructed inputs. The family must contain or omit the candidate as stated:
   - size exactly `n.min` (omitted) and `n.min + 1`;
   - events in one arm exactly `d0.min` (kept) and `d0.min − 1` (omitted);
   - a second condition that removes exactly `rmin` subjects (omitted) and `rmin + 1`;
   - a condition with prevalence below `minp` (omitted).
4. **GBSG data, Table 4 forest settings.** The family has 1,410 candidates; the winner is `{er <= 0} & {size <= 35}` with 61 subjects; both assertions pass.
5. **`m1.threshold`.** With a finite value on the GBSG data, both assertions pass and the family shrinks as the native filter implies.
6. **Refusals.** Each unsupported setting in the table above gives an error that names it.
7. **Fixed-family functions.** One small seeded example that pins the results of the eight `fs_ff_*` functions to the values the reference build gives. The removed test file was the only one that reached this code.

Commit Phases 2 and 3 together, locally.

## Phase 4: verification script

Write `development_experimental/exact_forest_replay_2026-12-07/verify.R` and run it against the build of the Phase 2–3 commit, installed into a temporary library.

| Check | Must hold |
|:--|:--|
| V1 proof-of-concept regression | With the proof of concept's banks (5,000 / 1,000 / 500): on the GBSG data, and on trial h15 20941 at thresholds 1 / 1, the six procedures for both targets equal the proof of concept's exact-route values to 1e-8, or to the precision its CSV files store if that is coarser. If a value differs, find the states at which the two selectors differ and the native step responsible. A difference fully explained by the near-duplicate step or the strict effect screen is reported with its size and is not a failure. Any other difference is a failure |
| V2 pilot failures | The seven pilot trials that stopped, at thresholds 1 / 1 (table below): `fs_ff_forest_family()` returns without error in all seven and selects the rule the pilot recorded. For each, record which candidate the size-only family would have selected at zero perturbation, and its native status |
| V3 breadth | Trials 10001–10200 (h10) and 20001–20200 (h15), each at thresholds 1 / 1 and at 0.90 / 0.80: 800 analyses. `fs_ff_forest_family()` returns without error in **every one**. In each identified trial, the selector and the literal pipeline agree at zero perturbation and at 1,000 perturbed states `beta + crossprod(Psi, xi)` from a seeded Gaussian bank. Count the states at which the near-duplicate step removed a candidate, and those at which it changed the winner |
| V4 end to end | For the first 20 identified trials per setting at 0.90 / 0.80, with banks 5,000 / 1,000 / 500: all six procedures are available for both targets, or each gap is listed with its reason |
| V5 fixed-family results | Gate G1.2 again, on this build: still `identical()` to the reference build |
| V6 file scope | Gate G1.4 again, on the final tree. List every file added, modified and deleted since the Base |
| V7 build and tests | The package builds and installs. The new tests pass. Run the package's test suite and `R CMD check` (no manual; vignettes not rebuilt). An error is a failure. List every warning and note, and say for each whether it comes from a file this task touched |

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
- Trials: `simulate_from_dgm(dgm, n = 500, analysis_time = 84, cens_adjust = log(1.5), seed = 2026120700L + id)` under L'Ecuyer-CMRG, with `grade3 = as.integer(grade == 3)` added, and `seedit = 1026120700L + id`.
- Read the pools `h10_dgm_v01.rds` and `h15_dgm_v01.rds` from `/home/larryleon/Documents/GitHub/fs-post-selection/manuscript_rev2/analyses/gbsg_table3_S7_S9_2026-12-07_v01/results/pools/` if present (read-only). Otherwise build them as the proof-of-concept task describes, with `target_hr_harm` 1.0 for h10 and 1.5 for h15.

**Compute.**

| Run | Size | Workers | Expected wall-clock |
|:--|:--|:--|:--|
| G1.2 and V5 | Two processes each time | 1, plus 2 in the parallel case | A few minutes each |
| V3 | 800 analyses, about 20 s each, plus the literal checks | Up to 60 | About 15 minutes |
| V4 | 40 analyses, about 1 minute each | Up to 40 | A few minutes |
| V7 | The package's test suite and one `R CMD check` | As the package sets | Report the time |

**Gate G4:** any of V1–V7 fails → stop and report.

## Phase 5: install, report, commit

1. Install the Phase 2–3 commit into a new library, `~/R/fs-mr-dev/<first 12 characters of that commit>`, made the same way as `~/R/fs-mr-dev/d7273caf1919`. Leave the existing library untouched.
2. Write `REPORT_fs_exact_forest_replay_v01.md` in the new folder, containing:
   - **Outcome first:** G0, G1.1–G1.5, the Phase 3 tests and V1–V7 as PASS or FAIL.
   - **What was removed, moved and added:** the inventory against the two tables in Phase 1, with every difference; the G1.1 table; the G1.4 and V6 file lists.
   - **Records that no longer run.** Scripts under `development_experimental/` and `dev/` that call a removed function, listed and left as they are. Any line of `CLAUDE.md` or `AGENTS.md` that names a removed function, quoted and left as it is.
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
- removing the files in the Phase 1 "Remove" table, and the references to them that Phase 1a allows;
- the new file `R/fs_ff_engine.R`, holding the 12 functions with the one permitted change;
- the edits to `R/fs_mr_fixed_family.R` listed in step 1c;
- the new file `R/fs_mr_forest_family.R` with the two functions;
- regenerated `NAMESPACE` and man pages, and removing `digest` from `DESCRIPTION` if nothing else uses it;
- the new tests;
- the verification folder, scripts and outputs;
- the G1.2, V3, V4, V5 and V7 runs, at up to 60 workers;
- building into temporary libraries, and reading `~/R/fs-mr-dev/d7273caf1919`;
- installing the Phase 2–3 commit into a new directory under `~/R/fs-mr-dev/`;
- reading the fs-post-selection pool files;
- local commits;
- copying the report to `~/Downloads`.

**Not authorized:**
- any change to a file that exists in tag `v0.5.0`, other than the accounted-for lines of `NAMESPACE` and `DESCRIPTION`;
- any change to the formals or bodies of the 12 moved functions beyond the one permitted line;
- renaming or refactoring the moved functions;
- any change to `R/fs_mr_fixed_family.R` beyond step 1c;
- keeping `mr_exp_forestsearch_ci()` or any part of its DINA, GRF or forest-search routes in another form;
- editing `CLAUDE.md`, `AGENTS.md`, or existing files under `dev/` or `development_experimental/`;
- weakening an assertion, a test or a tolerance;
- changes in fs-post-selection;
- changing or deleting `~/R/fs-mr-dev/d7273caf1919`;
- any other simulation;
- pushing.
