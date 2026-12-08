# REPORT: exact native replay on the forest-search route of `mr_exp_forestsearch_ci()`

Task: `dev/tasks/TASK_fs_exact_forest_replay_v03.md`, with
`STATUS_fs_exact_forest_replay_v02_stopped.md` as its second input. Branch
`experimental/mr-development`; nothing pushed. Mon 7 – Tue 8 Dec 2026.

## Outcome

| Gate | Result | Evidence |
|:--|:--|:--|
| G0 | PASS | Branch and HEAD `662df03f`; the only untracked item was the v02 record folder; `~/R/fs-mr-dev/d7273caf1919` records `RemoteSha d7273caf…`. Task copied and committed alone (`19271faf`) |
| G1 | PASS | `git revert 662df03f` applied cleanly (`89fa2acd`); package files equal `d7273caf` again (`git diff d7273caf 89fa2acd -- R inst src NAMESPACE DESCRIPTION man tests` is empty). `git diff --name-status 814a82d7 023f7543` lists only the v03 task copy and the record folder. `R CMD build` on the working tree succeeds; the installed build has `mr_exp_forestsearch_ci()` and loads |
| G2.1 fixed-family code untouched | PASS | `g2/g2_1_identity.csv` (12 of 12 functions identical in formals and body), `g2/g2_1_results_compare.csv` (every fixture `identical()`; parallel equals sequential) |
| G2.2 DINA and GRF untouched | PASS | `g2/g2_2_compare.csv`: the only differing leaves are 8 timing fields (listed below) |
| G2.3 released files untouched | PASS | `git diff --name-status v0.5.0 HEAD -- R src inst`: additions only |
| G2.4 GBSG, Table 4 forest settings | PASS | `g2/g2_4_gbsg.log`: family 1,410; winner `{er <= 0} & {size <= 35}` (61); Assertions A and B pass; 12 of 12 rows available |
| Phase 3 tests | PASS | `tests/testthat/test-mr-exp-forest-exact.R` (new, 154 expectations) and `test-mr-exp-forest-newdata.R` (updated, 19): all pass with `load_all()` and against the installed build (V7) |
| V1 proof-of-concept regression | PASS | 24 of 24 values within 1e-8 (largest difference 4.4e-15) |
| V2 pilot failures | PASS | 7 of 7 run, calibrate and select the recorded rule, size and events |
| V3 breadth | PASS | 800 analyses, 0 errors, 503 identified; 0 of 503,000 states disagree with the literal pipeline |
| V4 end to end | PASS | 40 trials, 480 of 480 procedure-target rows available, no gaps (second run; see the V4 note) |
| V5 regression | PASS | G2.1 and G2.2 again on the Phase 3 build: same results as G2 |
| V6 file scope | PASS | No released file under `R`, `src`, `inst` modified or deleted |
| V7 build and tests | PASS | `R CMD build` on the working tree and install succeed. The new and updated tests pass against the installed build (173 expectations, 0 failed, 0 skipped). Package test suite: 760 tests, 9,525 expectations, 0 failed, 0 errors. `R CMD check --no-manual --no-build-vignettes`: 0 errors, 2 warnings, 0 notes, neither warning from a file this task touched (second run; see the V7 note) |

**V4 note.** The first V4 run printed `V4 FAIL` with "0 of 0 procedure-target
rows". The fault was in `verify.R`'s summary code, not in the route. All 40
trials had succeeded, so the `rbindlist()` of their results had no `error`
column. `is.na(tab$error)` was then `logical(0)`, and the filter dropped every
row, so the gate's condition was never evaluated. Its raw output,
`verify/V4_run1_summary_bug/V4_intervals.csv`, already held 480 rows from 40
trials, all available. I added the missing columns before filtering, changing
nothing in the criterion, and reran V4 in full. The rerun passed with the same
trials and values. Run 1's output is kept in `verify/V4_run1_summary_bug/`.
This is reported here rather than treated as a gate failure because no part of
the route disagreed. Larry may read it otherwise.

**V7 note.** The first V7 run printed `V7 PASS` with the same results as the
second. Its `Rscript` process then exited with status 1 on `object 'nxt' not
found`. While it ran, I edited the V3 and V4 sections of `verify.R`. Rscript
reads its file incrementally, so after the last expression it resumed at its
old byte offset in the longer file and evaluated a fragment of `check_V7()` at
top level. The checks themselves had completed under the code loaded at
startup. I reran V7 with `verify.R` unchanged; its checksum was confirmed
identical before and after the run. The rerun exited 0. Run 1's output is kept
in `verify/V7_run1/`.

## What changed

### Commits

| Commit | What |
|:--|:--|
| `19271faf` | Task v03 copied into `dev/tasks/`, committed alone |
| `89fa2acd` | `git revert 662df03f` (v02 Phase 1): `mr_exp_forestsearch_ci()`, its modules, the compiled scanner and the fixed-family engine's private location restored as at `d7273caf` |
| `023f7543` | v02 record: `development_experimental/exact_forest_replay_2026-12-07/` with the v02 stop note and its Gate G1 evidence |
| `1117433d` | Phase 2: the exact replay route, removal of the forest-only code, documentation, updated test, G2 evidence |
| `44a7c2c4` | Phase 3: tests, and the DINA / GRF pin record (`p3/`) |
| (this commit) | Phase 4–5: `verify.R`, its outputs (`verify/`) and this report |

### Package files added, modified and removed since `d7273caf`

From `verify/V6/V6_files_since_d7273caf.csv`. The remaining entries in that
list are the task copies (v01 POC, v02 and v03), the POC folder
`development_experimental/exact_replay_poc_2026-12-07/`, the v02 record folder
and this task's `forest_ci_fix_2026-12-07/` folder.

| Status | File |
|:--|:--|
| A | `inst/mr-exp/mr_exp_forest_exact.R` (the replay module, sourced into the closure) |
| A | `tests/testthat/test-mr-exp-forest-exact.R` |
| M | `R/mr_exp_forestsearch_ci.R` |
| M | `R/mr_exp_api_docs.R` and `man/mr_exp_forestsearch_ci.Rd` |
| M | `inst/mr-exp/mr_exp_native_reference.R` |
| M | `inst/mr-exp/mr_exp_native_calibration.R` |
| M | `NAMESPACE` (`useDynLib` removed) |
| M | `tests/testthat/test-mr-exp-forest-newdata.R` |
| D | `inst/mr-exp/mr_exp_forest_consistency.R` |
| D | `src/mr_exp_forest_winners.c` (the `src/` directory is gone) |
| D | `R/mr_exp_forest_worker.R` (held only the `useDynLib` roxygen tag) |

`R/fs_mr_fixed_family.R`, `inst/mr-exp/source-identity.csv`, `CLAUDE.md`,
`AGENTS.md`, `DESCRIPTION` and every file in `v0.5.0` are unchanged. No file a
symlink in `development_experimental/mr_exp/` points to was deleted.
`mr_exp_forest_consistency.R` was not a symlink target.

### Phase 2d inventory: code that served only the old forest route

| Item | Where | Action |
|:--|:--|:--|
| Capture of the released MR option's frame for forest search (`forest` argument; `saved$forest_frame <- parent.frame()` in `.fs_mr_assemble`; the forest branches for `df`, `ids` and `saved$bank`) | `inst/mr-exp/mr_exp_native_reference.R`, `mr_exp_native_runtime()` and `mr_exp_native_reference()` | Removed; the DINA / GRF path is unchanged |
| Forest selector hook (`selector = NULL` argument and its use) | `inst/mr-exp/mr_exp_native_calibration.R`, `mr_exp_native_calibration()` | Removed. `clinical_fit` kept: the precision chain (`R/mr_exp_application_chain.R:143`) passes it |
| Old forest family, floors and selector (`mr_exp_forest_clinical`, the forest admission floors, the forest consistency selector) | `inst/mr-exp/mr_exp_forest_consistency.R` | File removed |
| Compiled winner scanner | `src/mr_exp_forest_winners.c`, `R/mr_exp_forest_worker.R` (`useDynLib`) | Removed. The new selector does not use it: it does not reproduce near-duplicate removal or the `sort_subgroups()` ties |
| Forest branches of the wrapper: the forest conditioning text, the forest reason block, the `clinical` / `selector` construction and `calibrated$conditioning` | `R/mr_exp_forestsearch_ci.R` | Removed. The forest route now returns from `mr_exp_exact_forest_ci()` before the DINA / GRF code |
| `mr_exp_forest_family`, `_fit`, `_selector`, `_layers`, `_observed`, `_analyze`, `_event_counts` | `inst/mr-exp/mr_exp_forest_identifier.R` | **Kept.** No route calls them any more, but `mr_exp_precision_source_identity()` `mget`s every function listed in `inst/mr-exp/source-identity.csv`, so removing them would break the DINA / GRF precision workflow. `mr_exp_observed_replay_state()` from the same module is used by the new route (`keep_winners`) |

### Changed test expectations (`tests/testthat/test-mr-exp-forest-newdata.R`)

| Test | Before | After | Reason |
|:--|:--|:--|:--|
| 1 | Tested the old installed forest rule (compiled scanner, inclusive effect floor, first maximal row) | Tests `mr_exp_exact_params()` / `mr_exp_exact_selector()` / `mr_exp_exact_literal()` on the same table: expected winners `c(1, 1, 3, 1, NA, NA)`, both from the selector and from the literal pipeline; a rounded Pcons of 0.90 (`qnorm(0.95)`) passes and 0.89 (`qnorm(0.9465)`) fails; at zero perturbation a hazard ratio equal to `hr.threshold` (1.5) is not admitted | The scanner and the old floors were removed. The old test assumed an inclusive effect screen; the native screen is strict (`hr > hr.threshold`, `subgroup_search.R`) |
| 2 | Called the route with `mr_inference_args = list(ci_method, ij_residual, …)` and without `stop_threshold` | Adds `stop_threshold = NULL`, drops `ci_method` / `ij_residual` and adds `expect_identical(unique(rows$source), "exact replay family")`. Every other expectation is unchanged | Section 2b refuses those MR controls and requires `stop_threshold = NULL`; the source label is new |

## The route as it now works

For `subgroup_method = "consistency"` (`R/mr_exp_forestsearch_ci.R` calls
`mr_exp_exact_forest_ci()` in `inst/mr-exp/mr_exp_forest_exact.R`):

1. **Settings** (section 2b) are checked before the search, by name, and checked again after it on the values the native stages received (`mr_exp_exact_check_args()` and the "Received settings" block). Refusals have class `mr_exp_forest_refusal`. A saved `forestsearch` fit is refused.
2. **Native search.** `forestsearch()` runs unchanged, with `mr_inference = FALSE`, through scoped copies (`mr_exp_exact_runtime()`). `forestsearch()` and `subgroup.search()` keep their own bodies, and recorders with the native formals capture the arguments that `search_combinations_parallel()` and `subgroup.consistency()` receive. There is no `trace()`, and nothing in the namespace changes.
3. **Alignment check.** The captured `yy`, `dd` and `tt` are compared with the analysis data's columns, the consistency stage's data and `df.est`, including subject IDs.
4. **Family.** Every enumerated combination is evaluated by the native `get_covs_in()` and `evaluate_combination_with_status(disable_effect_floor = TRUE)`. The family is the status-7 combinations in enumeration order, with the native `m1.threshold` filter applied when it is finite.
5. **Assertion A**, comparing the replay with the native search:
   - the status tallies (status 7 with `HR <= hr.threshold` recoded as 6) equal `filter_counts`;
   - the effect-screen survivors equal `hr.subgroups` (identical `n`, `E` and `d1`; HR and its limits within 1e-12 relative).
6. **Fit.** `fs_ff_fit()` fits the family and its induced complements. A non-finite coefficient, scale or influence stops with class `mr_exp_forest_unreplayable`. The coefficients must equal the search's log hazard ratios to 1e-8.
7. **Assertion B**, at zero perturbation:
   - the admitted set equals the native passers, matched through the native candidate identifier `g = kk`;
   - each rounded consistency value equals the native `Pcons`;
   - the winner's membership equals `sg.harm.id`.

   A mismatch in either assertion stops with class `mr_exp_forest_mismatch`, never an unavailable row.
8. **MR.** The observed state comes from `fs_ff_observed()` and the two-level calibration from `fs_ff_calibrate()`, the same engine code the `fs_ff_*` functions use. The selector (`mr_exp_exact_selector()`) is a closure over fixed per-candidate vectors only, with a `baseenv()` parent, so it can be sent to workers without the data or the fit.

**Observed-bank default.** With no `calibration$observed_bank`, the route
draws the bank the released MR option would draw for the same call
(`mr_exp_exact_observed_bank()`). The rule is `set.seed(mr_inference_args$seed`,
or `seedit` when the seed is absent), under the caller's RNG kind, followed by
`.fs_mr_multipliers(n, draws, "gaussian")` with `draws` defaulting to 2000.
The route always uses Gaussian multipliers: as on the DINA / GRF routes, the
wrapper's default multiplier is Gaussian, not the package's `"poisson"`.

*Confirmation* (`verify/bank/bank_confirmation.csv`). The released option was
run inside `forestsearch(mr_inference = TRUE)` through scoped copies of
`forestsearch()` and `fs_mr_inference()`, with a recorder on
`.fs_mr_multipliers()`. Its bank was `identical()` to the route's bank in three
cases:
- GBSG under Mersenne-Twister, with an explicit seed and 1,000 draws;
- GBSG under L'Ecuyer-CMRG, with the seed and draws defaulted;
- trial h15 20941 under L'Ecuyer-CMRG, with the seed and draws defaulted.

In each case, the route run without a supplied observed bank gave
`res$calibration$observed` `identical()` to `fs_ff_observed()` applied to the
released bank.

**Output.** The class is `mr_exp_calibration`, as before.

`intervals` holds 8 rows: targets `selected` and `complement`, crossed with the
methods:
- `Naive unadjusted`;
- `Original normal MR-IJ`;
- `calibrated_ij`;
- `calibrated_ordinary`.

Its columns are as before. `source` is `"exact replay family"` on every row.
`fs_ff_simultaneous(result, star)` adds Simultaneous and MR-simultaneous.

`calibration` holds:
- `fit`, `winner`, `selector`, `observed`, `states`, `counts`, `quantiles`;
- `bank_sizes`, `seed`, `bank_seeds`, `bank_origins`;
- `family`, which carries:
  - `diagnosis`: counts by native status, for all enumerated combinations and for the size-only family;
  - `status`: per `kk`;
  - `family_size`, `size_only_family_size`;
  - `m1_removed`, `m1_threshold_acts`, `n_lt_10_can_act`;
  - `settings`, `tally`, `assertions`.

`analysis`, `members`, `subject_id` and `conditioning` are kept.

**Source identity of the precision workflow** (`g2/g2_source_identity.csv`).
Four entries change, and so does the `mr_exp_forest_selector` binding, which
now comes from the identifier module.
- "Installed definitions" changes for:
  - `mr_exp_forestsearch_ci.R`;
  - `mr_exp_forest_identifier.R`;
  - `mr_exp_native_reference.R`;
  - `mr_exp_native_calibration.R`.
- "Shipped source" changes for `mr_exp_native_reference.R` and `mr_exp_native_calibration.R`.

As a result, precision checkpoints recorded under the `d7273caf` build are not
reused by this build: the workflow recomputes rather than resuming. The
reference build already reported a fresh (non-manifest) identity.
`source-identity.csv` was not edited.

## Coverage of the native algorithm

| Native step | Native code | Replay | Where | Checked by |
|:--|:--|:--|:--|:--|
| Enumeration | `get_covs_in()` over `combo_info` | Exact: every `kk`, the native function on the captured inputs | `mr_exp_exact_enumerate()` | Assertion A tallies (every run); V3 |
| Variance (0) | `has_positive_variance()` | Exact: native `evaluate_combination_with_status()` | same | Assertion A; test 3 |
| Prevalence (1) | `meets_prevalence_threshold(minp)` | Exact | same | Test 3 (9 / 400 < 0.025 omitted) |
| Redundancy (2) | `extract_idx_flagredundancy(rmin)` | Exact | same | Test 3 (removes exactly 5: omitted; 6: kept) |
| Event minima (3) | `meets_event_criteria(d0.min, d1.min)` | Exact | same | Test 3 (`d0.min`: kept; `d0.min − 1`: omitted) |
| Size (4) | `nx <= n.min` | Exact | same | Test 3 (`n.min`: omitted; `n.min + 1`: kept) |
| Fit (5) | existence, `coxph`, `survfit` | Exact. A status-5 combination is re-evaluated with the floor on to record its native status. Non-finite family fits are refused (`mr_exp_forest_unreplayable`) | `mr_exp_exact_enumerate()`, `mr_exp_exact_forest_ci()` | Assertion A. Not observed in GBSG or the 800 V3 analyses (`added_fit = 0`) |
| Effect screen | `hr > hr.threshold`, strict; `has_subgroups` gate `any(HR > hr.consistency)` | Exact at every state: strict screen, then the gate over screen survivors | `mr_exp_exact_rule()` steps 1–2 | Tests 1, 4; V1, V3 literal agreement |
| `m1.threshold` | consistency stage: drop NA `m1`, keep `HR >= hr.threshold & m1 <= m1.threshold` | Exact on the family (m1 is fixed). The inclusive `HR >= hr.threshold` re-filter is applied at every state. Refused when `pconsistency.threshold <= 0` and the filter removes candidates (the gate would range over excluded candidates) | `mr_exp_exact_forest_ci()`; rule step 3 | Test 5 (GBSG, `m1.threshold = 30`) |
| Near-duplicate removal | `remove_near_duplicate_subgroups()`: columns 2:10 rounded to 0.001, first kept in `(-HR, K)` order | Exact at every state, on the native key and order, with HR and limits moved by `exp(b − b_obs)` | rule step 4 | Test 2 (against the native function); V1, V3 (acted in 434,700 of 503,000 V3 states; changed the winner in none) |
| Preview sort and cap | `sort_subgroups_preview(-HR, K)`; `stop_Kgroups` | Sort exact (order used for duplicates and ties). Cap: refused unless `max_subgroups_search = Inf` | rule steps 4 and 6; `mr_exp_exact_check_args()` | Test 6 |
| `N.x < 10` | skip candidates with fewer than 10 subjects, after duplicate removal | Exact (`nmask`). Cannot act when `n.min >= 9`: `n_lt_10_can_act` was FALSE in all 800 V3 analyses and on GBSG | rule step 5 | Recorded per analysis |
| Consistency | `round(max(0, 2Φ((b − log hcons)/se) − 1), digits) >= pconsistency.threshold`, `resample` closed form | Exact: the threshold form via `.fs_pcons_eff()`, with the literal rule inside a 1e-9 band, bracket-checked per candidate. `split` refused | `mr_exp_exact_params()`, rule step 5 | Test 1 (inclusive at 0.90); Assertion B `Pcons` equality; V3 |
| `stop_threshold` | two-stage early stop | Refused unless `stop_threshold = NULL` (the error says to pass it). `use_twostage` is allowed: under `resample` the two-stage path is bypassed and rows are identical | `mr_exp_exact_check_args()` and the received-settings check | Test 6 |
| Final sort and pick | character row (hr to 15 significant digits), `sort_subgroups(-hr, K)` (maxeffCons) | Exact: `max.col` on HR, with near-ties resolved literally in the order (15-digit hr, K, exact HR, enumeration) | rule step 6 | Test 1 (ties); V1, V3 |

Also refused by name:
- `sg_focus` other than maxeffCons;
- non-survival outcomes and `effect_measure` other than HR;
- `use_lasso`, `use_grf` and `use_dina`;
- `grf_res`, `grf_cuts`, `dina_res` and `dina_cuts`;
- `adjust_covariates`;
- `mr_inference`;
- `mr_inference_args` other than `multiplier = "gaussian"`, `draws`, `seed` and `include_complement = TRUE`.

## V2: the seven pilot trials, thresholds 1 / 1

All seven run without error, calibrate (banks 5,000 / 1,000 / 500, as in the
proof of concept) and select the recorded rule, size and events. Assertions A
and B pass, and all 12 procedure-target rows are available.

The last columns show the candidate the size-only family (K ≤ 2, size ≥ 60)
selects at zero perturbation, under the proof of concept's threshold selector.
In every trial it is not a native candidate. Its native status is the
criterion behind the earlier failure.

| Setting | ID | Selected rule | Size | Events | Family / size-only | Size-only winner | Size | Events | HR | Native status: criterion |
|:--|:--|:--|--:|:--|:--|:--|--:|:--|--:|:--|
| h10 | 10970 | `{age <= 53} & {grade3}` | 67 | 15 / 24 | 1324 / 1471 | `{age <= 53} & {nodes <= 1}` | 83 | 5 / 14 | 2.80 | 3: event minima (d0 = 5 < 10) |
| h10 | 10971 | `{age <= 46} & {size <= 26}` | 72 | 19 / 24 | 1516 / 1693 | `{size <= 21} & {nodes <= 3}` | 83 | 9 / 20 | 2.17 | 3: event minima (d0 = 9 < 10) |
| h10 | 10993 | `{pgr <= 38} & {size <= 20}` | 65 | 13 / 21 | 1414 / 1590 | `{pgr <= 20} & {size <= 20}` | 60 | 12 / 19 | 2.13 | 4: size (60 = n.min) |
| h15 | 20941 | `{er <= 8} & !{meno}` | 65 | 18 / 27 | 1435 / 1587 | `{pgr <= 8} & !{meno}` | 60 | 15 / 28 | 1.83 | 4: size (60 = n.min) |
| h15 | 20947 | `{er <= 13} & !{pgr <= 3}` | 90 | 25 / 26 | 1344 / 1469 | `{pgr <= 28} & {age <= 46}` | 60 | 15 / 24 | 1.85 | 4: size (60 = n.min) |
| h15 | 20957 | `{pgr <= 78} & {nodes <= 1}` | 85 | 10 / 23 | 1333 / 1489 | `{pgr <= 46} & {nodes <= 1}` | 75 | 9 / 20 | 2.01 | 3: event minima (d0 = 9 < 10) |
| h15 | 20995 | `{pgr <= 15} & !{meno}` | 76 | 20 / 34 | 1433 / 1580 | `{er <= 6} & !{meno}` | 60 | 18 / 24 | 2.89 | 4: size (60 = n.min) |

Source: `verify/V2/V2_pilot_trials.csv`.

## V3 summary

There were 200 trials per setting at each threshold pair, analysed through the
family and assertion stage only: a scoped copy of the route whose
`make_banks()` returns the route's frame. In each identified trial, the
selector was compared with the literal pipeline at zero perturbation and at
1,000 states `beta + crossprod(Psi, xi)`, where `xi` comes from L'Ecuyer-CMRG
with seed `2026620700 + id`.

| Setting | Thresholds | Trials | Identified | Family size: median (min–max) | Size-only adds: median per trial | Added by redundancy / event minima / size (total) | States with duplicate removal | Winner changed by removal | Literal disagreements |
|:--|:--|--:|--:|:--|--:|:--|--:|--:|--:|
| h10 | 1 / 1 | 200 | 59 | 1412.5 (1201–1541) | 157.5 | 22,842 / 8,336 / 1,279 | 48,073 of 59,000 | 0 | 0 |
| h10 | 0.90 / 0.80 | 200 | 143 | 1412.5 (1201–1541) | 157.5 | 22,842 / 8,336 / 1,279 | 123,152 of 143,000 | 0 | 0 |
| h15 | 1 / 1 | 200 | 114 | 1413 (1227–1539) | 157 | 23,132 / 7,589 / 1,325 | 97,256 of 114,000 | 0 | 0 |
| h15 | 0.90 / 0.80 | 200 | 187 | 1413 (1227–1539) | 157 | 23,132 / 7,589 / 1,325 | 166,219 of 187,000 | 0 | 0 |

Additional results:
- **Size-only additions.** The size-only family adds no candidate by variance, prevalence or fit.
- **Family sizes.** They are the same at both threshold pairs, because the family is taken with the effect floor off.
- **Assertions and agreement.** All 800 analyses pass both assertions, and every identified trial agrees with the literal pipeline at zero perturbation.
- **Near-duplicate removal.** It acts in most states but never changed a winner. V3 did not record how many removed pairs share their membership. When they do, the kept and the removed candidates are the same subgroup, and the winner cannot change. On GBSG most duplicate pairs are of this kind (Phase 2 check).
- **Records.** Sources are `verify/V3/V3_summary.csv` and `verify/V3/V3_analyses.csv` (one row per analysis).

## V1, V4–V7 details

- **V1** (`verify/V1/`).
  - GBSG: family 1,410, winner `{er <= 0} & {size <= 35}` (61).
  - h15 20941: family 1,435, winner `{er <= 8} & !{meno}` (65).
  - The six procedures for both targets equal the proof of concept's exact-route values. The largest absolute difference over `estimate`, `lower_95`, `upper_95` and the two-sided limits is 4.2e-15 on GBSG and 4.4e-15 on h15 20941.
  - On the 5,000 observed draws, near-duplicate removal acted in 4,060 draws (GBSG) and 4,194 (h15) without changing a winner.
  - The route's selector and the proof of concept's threshold selector agree on all 5,000 draws, so no difference needed explaining.
- **V4** (`verify/V4/`). The first 20 identified trials per setting at 0.90 / 0.80, banks 5,000 / 1,000 / 500:
  - 480 of 480 rows are available: 40 trials × 6 procedures × 2 targets;
  - per-trial rules and sizes are in `V4_per_trial.csv`;
  - V4's trials are exactly the first 20 identified per setting in the final V3 output.
- **V5** (`verify/V5/`).
  - `g2_identity.R` on the Phase 3 build: G2.1 identity PASS.
  - `g1_results.R` on the reference and Phase 3 builds: G2.1 results PASS.
  - `g2_dina_grf.R` on both builds: G2.2 PASS. The excluded fields are the same 8 as in G2.2, for DINA and GRF, new-data and saved-fit:
    - `analysis$minutes_all`;
    - `analysis$mr_inference$timing_seconds`.
  - `git diff d7273caf -- R/fs_mr_fixed_family.R` is empty.
  - The `.rds` outputs (21 MB) are not committed.
- **V6** (`verify/V6/`).
  - Versus `v0.5.0` under `R src inst`: 14 files added, none modified or deleted.
  - Since `d7273caf`: 88 added, 7 modified and 3 deleted, all listed in `V6_files_since_d7273caf.csv`.
- **V7** (`verify/V7/`, second run).
  - Build: `R CMD build --no-build-vignettes --no-manual` of the working tree, 15.9 s. Install into a temporary library, 21.9 s.
  - New and updated test files against the installed build (`NOT_CRAN=true`): 173 expectations, 0 failed, 0 skipped, 42.0 s.
  - Package test suite (`devtools::test()`): 760 tests, 9,525 expectations, 0 failed, 0 errors, 3 skipped, 38 testthat warnings, 811.8 s.
    - The warnings come from 7 test files, none touched by this task: `test-cross-outcome-parity.R` (12), `test-return-shape-contract.R` (9), `test-mrct_inject_dgm.R` (6), `test-downstream-consumers.R` (5), `test-get-fsdata-diagnostics.R` (4), `test-input-validation.R` (1) and `test-subgroup-sims.R` (1).
    - The skips are in `test-cross-outcome-parity.R` (2) and `test-cv-no-subgroup-edges.R` (1).
    - Per-test detail: `V7_test_suite.csv`.
  - `R CMD check --no-manual --no-build-vignettes`, 108.7 s: `Status: 2 WARNINGs`, 0 errors, 0 notes (`V7_00check.log`, `V7_check_findings.csv`). Neither warning comes from a file this task touched. Both come from `vignettes/forestsearch.qmd` having no built copy in `inst/doc`, a consequence of building with `--no-build-vignettes`:
    - `checking files in 'vignettes'`: "Files in the 'vignettes' directory but no files in 'inst/doc'";
    - `checking package vignettes`: "Directory 'inst/doc' does not exist".

## Timings (for planning the GBSG run)

| Call | Time |
|:--|:--|
| `mr_exp_forestsearch_ci()` on GBSG (n = 686, family 1,410), banks 5,000 / 1,000 / 500, sequential | 69.7 s (V1) |
| Same on h15 20941 (n = 500, family 1,435) | 63.4 s (V1) |
| Same with banks 1,000 / 200 / 200 (G2.4) | 23.3 s |
| A trial (n = 500) end to end at 0.90 / 0.80, banks 5,000 / 1,000 / 500, 40 concurrent | median 151 s (131–163); 40 trials in 164 s wall-clock (V4) |
| Pilot trials at 1 / 1, same banks, 7 concurrent | 85–106 s (V2) |
| Family and assertion stage only (search, enumeration, fit, assertions), 60 concurrent | median 21–40 s per analysis by setting (V3); 800 analyses in 468 s wall-clock |
| Selector, G ≈ 1,400 candidates × 1,000 states | median 0.36–0.45 s per call under 60-way load (V3); 0.06 s per 500 states single-process (Phase 2) |
| Literal pipeline, 1,000 states | median 12–16 s (V3); used only for verification |
| Observed-bank confirmation (3 cases, 2 forest searches each) | 95 s |

## The new library

`~/R/fs-mr-dev/44a7c2c40f02`, made the same way as `~/R/fs-mr-dev/d7273caf1919`:
- `remotes::install_git(ref = "44a7c2c40f028534612192c371400cc0eb617ab6", dependencies = FALSE, upgrade = FALSE, build_vignettes = FALSE)`;
- one package, `RemoteType: xgit`, `RemoteSha: 44a7c2c40f028534612192c371400cc0eb617ab6`.

There are two differences:
- **Source URL.** It was installed from the local repository (`RemoteUrl: file:///home/larryleon/Documents/GitHub/forestsearch`), because the commit is not pushed. The reference records the GitHub URL.
- **Built field.** It has no platform (`R 4.6.2; ; …`), because the package no longer has compiled code.

It loads, and has `mr_exp_exact_forest_ci` in the closure and no compiled
symbol. `~/R/fs-mr-dev/d7273caf1919` was left untouched.

## Not covered

- **Settings the route refuses** (section 2b) are not replayed: LASSO, GRF or DINA candidates; non-survival outcomes; `split` consistency; `stop_threshold`; finite `max_subgroups_search`; `adjust_covariates`; and other MR controls.
- **`N.x < 10`** is implemented but could not act in any run, since `n.min = 60`. Only its condition (`n_lt_10_can_act`) was recorded.
- **The status-5 path:** the re-evaluation of a survfit failure with the effect floor on. It was not exercised in any data set here (no fit failures).
- **`m1.threshold`** was tested only on GBSG (test 5), not in V1–V4.
- **The `has_subgroups` gate and the inclusive consistency-stage re-filter** are binding only when `hr.consistency` exceeds `hr.threshold` or the two stages' thresholds differ. Neither occurs at 1 / 1 or 0.90 / 0.80. They are covered by the constructed tests (test 1) and by the literal comparison, not by a data set where they change the winner.
- **Near-tie resolution at 15 significant digits** is covered by constructed tests only. No V-run state needed it to break a tie between different subgroups.
- **Parallel calibration:** every V run calibrated sequentially within an analysis. Engine parallel = sequential is covered by G2.1 / V5 (`g1_results.R`).
- **The first V4 run's summary bug** is described in the Outcome section.
- **The V3 rerun:** V3 was run twice. The second run added the size-only addition counts by criterion. A probe script used before the rerun cleared the first run's `verify/V3/` folder. Both runs printed identical totals: 503 identified, 0 disagreements, 434,700 states with duplicate removal. V4 had read the first run's file, and its trial list equals the first 20 identified per setting in the second.
- **V7 timings** are from the second run, with no other job running. The first run's timings were measured while the V3 rerun used 60 workers.
