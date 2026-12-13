# REPORT: forestsearch, exact MR route for binary outcomes, Stage 0 (v01)

| | |
|:--|:--|
| Date | Sat 12 Dec 2026, pop-os |
| Task | `dev/tasks/TASK_forestsearch_binary_exact_route_v01.md`, SHA-256 `679a64117bd24537380c82467fcefef90a1b1f72cf4cf9c4bd377ca1b26be041` (matches the kickoff) |
| Start ref | `3e0247caec19b7c05a84e175deb0ed04a295a5fe`; task copy committed alone as `3b6d8fc9` |
| G0 | **Pass** (G0.1–G0.6) |
| Probes | 2 scripts, sequential, `devtools::load_all()` from the scratch directory; 142.6 s + 37.3 s = **180 s** in total |
| Status | **Stopped.** Stage 1 waits for Larry's go on the rows of the S0.6 table |

`path:line` refers to forestsearch at `3e0247c` unless another repository is named. "Route" means the forest-search route of `mr_exp_forestsearch_ci()` (`inst/mr-exp/mr_exp_forest_exact.R`).

## S0.6 Proposed Stage 1 scope

| Identifier × measure | Status | Files to change or add | CRAN copies | Tests (new files) | Test wall clock (est.) |
|:--|:--|:--|:--|:--|:--|
| Forest search × OR | **ready** (changes behaviour) | `inst/mr-exp/mr_exp_forest_exact.R` only (items F1–F8 below) | none | `test-mr-exp-binary-exact.R`; edit of `test-mr-exp-forest-exact.R:476-477` | ~1.5 min |
| Forest search × RR | **ready** (changes behaviour) | same file, same items | none | same file | ~1.5 min |
| Forest search × RD | **ready** (changes behaviour) | same file, same items | none | same file | ~1.5 min |
| DINA × OR | **ready, no code change**: runs complete today | none | none | `test-mr-exp-binary-dina-grf.R` | ~0.2 min |
| DINA × RR | **ready, no code change** | none | none | same file | ~0.2 min |
| DINA × RD | **refuse**: the native search refuses it (`R/forestsearch_helpers.R:1446-1460`, a CRAN file). Making it run would change DINA's admission floor, which is a method change in released code | none | — | refusal test in the same file | <0.1 min |
| GRF × OR | **ready, no code change** | none | none | same file | ~0.3 min |
| GRF × RR | **ready, no code change** | none | none | same file | ~0.3 min |
| GRF × RD | **ready, no code change** | none | none | same file | ~0.3 min |
| *Optional:* `fs_ff_fit` existence check under `adverse_outcome = FALSE` | **ready if approved** (changes behaviour; experimental exported function) | `R/fs_mr_fixed_family.R:118-130` | none | one case in `test-mr-exp-binary-exact.R` | <0.1 min |
| `mr_exp_forest_observed` / `mr_exp_forest_family` (old S4-engine identifier) | **leave survival-only** (recommendation): neither the route nor either rev2 file calls them | none | — | — | — |

Survival reference set (G1.1) plus the existing `test-mr-exp-forest-exact.R`: ~4 min. **Total Stage 1 test wall clock: about 10–12 min**, within the 20-minute cap.

**Forest-search changes F1–F8** (all in `inst/mr-exp/mr_exp_forest_exact.R`; the survival path keeps its current code, line for line, behind an outcome branch, so G1.1 is identity by construction and is also tested):

| # | Where | Today (survival-only) | Binary change |
|:--|:--|:--|:--|
| F1 | `:44-48` argument check | refuses any non-survival `outcome_type` and any `effect_measure` other than HR | allow `binary` with `OR`, `RR`, `RD`. Still refused: `continuous`, `count`, and binary `IRR`/`IRD` |
| F2 | `:405-407`, `:421` received settings | refuses any `estimator_fn` | allow the native binary estimator; still refuse `adjust_covariates` (unchanged) |
| F3 | `:433-440` settings | `gate_threshold = acall$hr.consistency`; Pcons uses `log(hr.consistency)` | binary: gate and Pcons threshold are the comparison-scale `consistency_threshold` (log for OR/RR, identity for RD), as the native gate (`R/forestsearch_main.R:3652-3658`) and the native closed form (`R/subgroup_consistency_helpers.R:1511-1527`, via `glm_resample_spec$comparison_threshold`) use. Read from the recorded consistency stage, and from the synced `acall$consistency.threshold` when that stage is not reached (`R/forestsearch_main.R:2622-2630`). The two are asserted equal when both exist |
| F4 | `:456-467` alignment | checks `a$dd` and `cons$df$Event` against `event.name` | binary: `forestsearch()` sets `Event <- rep(1L, n)` (`R/forestsearch_main.R:3469`) and records `event.name` as the outcome name (probe P1). Check `a$dd == 1` and `a$yy` against the outcome column |
| F5 | `:567-569` spec | hard-coded survival / HR | `outcome_type = "binary"`, the native `effect_measure`, `event.name = NULL`, the native `adverse_outcome` |
| F6 | `:232`, `:261-266`, `:328-329` perturbation of HR, L, U | `HR × exp(b − b_obs)` | binary: the search table is on the working scale (log-OR, log-RR, RD; `R/subgroup_search.R:1080-1088`, `create_result_row` `:1199-1212`), so HR, L and U move by `+ (b − b_obs)`. For OR/RR this is the survival rule on the log scale; for RD it is the same additive move on the identity scale |
| F7 | `:578` coefficient check | `fit$beta_sub` vs `log(tab$HR)` | binary: `fit$beta_sub` vs `tab$HR` (probe P1: max difference 0 for all three measures) |
| F8 | `:324-362` literal pipeline | HR scale, `log_hcons` | the same native functions on the working-scale table, with the F3 threshold. Used by the tests for state-by-state agreement, as in the 7 Dec report |

## Plain reading

1. **The forest-search route needs only surface changes for binary outcomes, and no new method.** For OR, RR and RD the existing native enumeration replay (`mr_exp_exact_enumerate()`) already reproduces the native binary search: status tallies equal `filter_counts`, and the effect-screen survivors equal `hr.subgroups`. `fs_ff_fit` returns the search's own coefficients exactly (max difference 0). The native consistency stage uses the same contribution scale: rebuilding `Pcons` from `fs_ff_fit` and the comparison threshold reproduces the native passers' `Pcons` identically. What is survival-specific is the refusal, the spec, the event-based alignment check, the threshold scale and the multiplicative HR move (F1–F8).
2. **DINA and GRF already run on a binary outcome** for OR and RR, and GRF also for RD. Each gives 8/8 interval rows plus 4/4 simultaneous rows, and its naive estimate equals a direct treatment-only fit of the selected rule. They need tests, not code.
3. **DINA with RD is refused by the native search itself**, in CRAN code (`.dina_assert_ratio_estimand`). Supporting it would be a method change to DINA, so the proposal is to keep refusing it.
4. **One limitation carries over from survival.** When a family candidate's consistency pieces fail, the native search falls back to random splitting (`R/subgroup_consistency_helpers.R:1528-1535`). The route cannot replay that and refuses the analysis (`mr_exp_forest_unreplayable`, `:571-577`). On ACTG175 no candidate hit this, for any measure. RD is the measure most exposed to it: the identity-link binomial fails at a 0/1 arm proportion, and RD has no existence check that would screen such a candidate out first. Keeping the refusal is consistent with the survival route, and is the proposal.
5. **For the rev2 application:** A2's forest search used `sg_focus = "effMaxSG"` (`A2doc:557-622`, inventory B6). The route supports `maxeffCons` only (`:37-39`), as Table 4's forest search did. The Stage 1 worked call therefore needs a forest-search setting decided by Larry (see Decisions).

## Decisions for Larry

| # | Question | Proposal |
|:--|:--|:--|
| D1 | Which rows of the S0.6 table go into Stage 1 | All *ready* rows; DINA × RD refused |
| D2 | Splitting fallback in a binary family (plain reading 4) | Keep the survival route's refusal (`mr_exp_forest_unreplayable`) for binary too; report its rate in any later simulation |
| D3 | The optional `fs_ff_fit` fix (S0.2, last item) | Include: it is three lines in an experimental function, and it only changes binary fits with `adverse_outcome = FALSE` |
| D4 | Settings for the Stage 1 worked call on ACTG175 (A2 used `effMaxSG`, which the route refuses) | A2's data and its thresholds (`hr.threshold = 1`, `hr.consistency = 1`, `pconsistency.threshold = 0.90`, `n.min = 60`, `d0.min = d1.min = 10`, `maxk = 2`, J = 10 cuts on cd40 and wtkg), with `sg_focus = "maxeffCons"` and `consistency_method = "resample"` |

## S0.1 Survival-specific points in the forest-search route

Read: `R/mr_exp_forestsearch_ci.R` (205 lines), `inst/mr-exp/mr_exp_forest_exact.R` (717), `inst/mr-exp/mr_exp_forest_identifier.R` (289), and their calls into `R/fs_mr_fixed_family.R` and the native search.

| `path:line` | What it does | CRAN file? | What binary needs there |
|:--|:--|:--|:--|
| `R/mr_exp_forestsearch_ci.R:92-93` | routes `consistency` to `mr_exp_exact_forest_ci()` | no | nothing |
| `inst/mr-exp/mr_exp_forest_exact.R:44-46` | refuses `outcome_type` ≠ survival | no | F1 |
| `:47-48` | refuses `effect_measure` ≠ HR | no | F1 |
| `:138-144` | calls native `evaluate_combination_with_status()` with `estimator_fn`, `df_clean` and `outcome_type` already passed through | no (calls CRAN) | nothing: the binary path of that function is taken as is (P1: tallies agree) |
| `:164` | floor-off survivor test `result[8] > hr.threshold` | no | nothing: both are on the working scale for binary (P1: `hr.threshold` received as 0 = log 1) |
| `:165-169` | status 5 re-evaluated with the floor on (comment on survfit) | no | nothing: harmless for GLM, where status 5 does not depend on the floor |
| `:197-198`, `:203` | literal and threshold form of Pcons with `log(hr.consistency)` | no | F3 |
| `:232`, `:261-266` | `HR = hr × exp(D)`, limits × `exp(D)` | no | F6 |
| `:328-329` | literal table moved by `exp(d)` | no | F6, F8 |
| `:405-407` | refuses a received non-survival `outcome_type` or an `estimator_fn` | no | F2 |
| `:421` | refuses an `estimator_fn` at the consistency stage | no | F2 |
| `:437` | `gate_threshold = acall$hr.consistency` (natural scale) | no | F3 |
| `:456-458`, `:464-467` | alignment against `event.name` / `cons$df$Event` | no | F4 |
| `:477-480` | tally names (`n_passed_cox` …) | no | nothing: binary `filter_counts` has the same names (P1) |
| `:567-569` | hard-coded survival/HR spec for `fs_ff_fit` | no | F5 |
| `:571-577` | refuses a family with a non-finite coordinate (splitting fallback) | no | keep (D2) |
| `:578-580` | `beta_sub` vs `log(tab$HR)` | no | F7 |
| `inst/mr-exp/mr_exp_forest_identifier.R:236` | `stopifnot(spec$outcome_type == "survival")` in `mr_exp_forest_observed()` | no | not on the route; no caller in `R/` or in the two rev2 files (`grep` of both repositories). Leave as is |

Everything below the route is outcome-generic: `fs_ff_observed`, `fs_ff_calibrate` and `fs_ff_simultaneous` have no outcome branch (`R/fs_mr_fixed_family.R:250,297,371,453`), and `log_scale` travels in the fit (`:153`).

## S0.2 The native binary search, by measure

| Element | OR | RR | RD | Source |
|:--|:--|:--|:--|:--|
| Search fit | fast `glm.fit` logit (tagged closure), treatment only | `glm` log-binomial; on non-convergence, modified Poisson (robust SE) | `glm` identity-binomial; on failure, logistic g-computation margins (tier 2), then raw proportions (tier 3, `converged = FALSE` but still estimable) | `R/forestsearch_main.R:2311-2340`; `R/glm_effect_estimators.R:402-466`, RD `:471-610`, RR `:741-808` |
| Method used on the ACTG175 family (P1) | fast logit (2,584) | `log_binomial` 2,584 | `identity_binomial` 2,584 | probe P1 |
| Coefficient, scale | log-OR | log-RR | RD, identity | `R/subgroup_search.R:1080-1088` |
| Search SE (L/U columns) | model-based `vcov` | model-based (log-binomial) or robust (Poisson) | model-based (tier 1); binomial two-sample (tiers 2–3) | as above; only enters the near-duplicate key |
| Outcome coding | `adverse_outcome = FALSE` → Y flipped to 1 − Y inside the estimator and the pieces | same | same | `R/glm_effect_estimators.R:403-410`; `R/consistency_resample.R:255-261` |
| Event minimums (status 3) | `d0.min`/`d1.min` on **raw** Y = 1 per arm (no flip) | same | same | `R/subgroup_search.R:641-646` |
| Size (status 4) | `nx <= n.min` rejects | same | same | `:658` |
| Prevalence, redundancy (1, 2) | native, outcome-free | same | same | `:612-627` |
| Estimability (status 5) | four cells ≥ 1; non-convergence → non-estimable | e0, e1 ≥ 1; non-convergence → non-estimable | **no check** (RD exists on any slice); tier 3 still estimable | `R/glm_effect_estimators.R:252-301`, `:415-427`, `:458-464` |
| Effect screen threshold | `log(hr.threshold)`, reject `<=` | same | identity; survival default 1.25 remapped to 0.05 | `R/forestsearch_main.R:2355-2459`; `R/subgroup_search.R:682` |
| Consistency threshold | `log(hr.consistency)` | same | identity; default 1.0 remapped to 0 | same |
| Gate (`has_subgroups`) | `any(HR > consistency_threshold)` on the working scale | same | same | `R/forestsearch_main.R:3652-3658` |
| Consistency-stage re-filter | `HR >= effect_threshold` (log) | same | identity | `:3713-3717` |
| `m1.threshold` | `m1` is NA for GLM; a finite threshold drops every candidate natively | same | same | `R/subgroup_consistency_main.R:620-635`; P1: `m1` all NA |
| Consistency pieces | `glm` logit | log-binomial, Poisson fallback on error or warning | identity-binomial with start values; no fallback | `R/consistency_resample.R:263-292` |
| Pieces NULL when | n0 or n1 < 3; error; NA coefficient; not converged; sigma_D non-finite or ≤ 0 | same | same | `:263-319` |
| Closed-form rate | `max(0, 2Φ((β − c)/σ_D) − 1)`, c = comparison threshold, rounded to `pconsistency.digits` | same | same | `R/consistency_resample.R:440-457`; `R/subgroup_consistency_helpers.R:1511-1527` |
| NA rate | fall back to splitting | same | same | `R/subgroup_consistency_helpers.R:1528-1535` |
| MR contributions | treatment column of `.dfbeta_glm` (HC3 one-step), σ_D = √Σ dfbeta² | same form, on the fit the pieces used | same form | `R/consistency_resample.R:168-176,308-318` |

**Every measure has a native MR contribution form**, so none needs a method proposal for the forest route.

Notes from the probes and the reading:

- The search coefficient and the pieces coefficient agree because a treatment-only binomial model is saturated: each link gives the arm-proportion contrast whichever fallback is taken. P1 confirms this: `max |beta_sub − search HR| = 0` for every measure.
- For RR, the search's fallback trigger (non-convergence) differs from the pieces' trigger (any error or warning). This changes only which fit the pieces use, and so σ_D. The route takes σ_D from the same pieces the native consistency stage uses (`fs_ff_fit` → `.fs_mr_assemble` → `.fs_mr_pieces` → `.consistency_glm_pieces`, `R/fs_mr_inference.R:61-97`), so this is replayed exactly.
- **`fs_ff_fit` existence check (optional fix, D3).** It builds the cells from the raw outcome (`R/fs_mr_fixed_family.R:118-130`), while the native estimator flips Y first when `adverse_outcome = FALSE`. For OR the cell rule is symmetric under the flip, and RD has no rule. For RR the rule needs e0, e1 ≥ 1 on the flipped scale (raw non-events). Family members pass this natively, and also pass the raw check whenever `d0.min, d1.min ≥ 1`. So the only coordinates affected are complements with zero raw non-events in an arm. Those are wrongly passed to the pieces, where the log-binomial fails and the coordinate becomes NA anyway. Not reached on ACTG175 (P1 RR with `adverse_outcome = FALSE`: 2,584/2,584 subgroup and complement coordinates finite).

## S0.3 DINA and GRF on a binary outcome (probe P2)

ACTG175 (arm 1 vs arm 3, `y_neg`, `adverse_outcome = TRUE`, N = 1,083), Table 4's per-method settings, A2's `dina_args`. Observed bank 200, outer 20, inner 20; `fs_ff_simultaneous(result, star)` with a 20-draw star bank.

| Method | Measure | Runs | Selected (n) | Interval rows available | Simultaneous | Naive estimate = direct treatment-only fit | Seconds |
|:--|:--|:--|:--|:--|:--|:--|--:|
| DINA | OR | yes | `{preanti >= 849.4} & {cd40 >= 338}` (98) | 8/8 | 4/4 finite | yes | 1.7 |
| DINA | RR | yes | same (98) | 8/8 | 4/4 finite | yes | 2.1 |
| DINA | RD | **refused natively** | — | — | — | — | 0.0 |
| GRF | OR | yes | `{wtkg > 77.112} & {cd40 > 441}` (86) | 8/8 | 4/4 finite | yes | 10.9 |
| GRF | RR | yes | `{wtkg > 84.37} & {cd40 > 368.2}` (95) | 8/8 | 4/4 finite | yes (0.4088) | 10.7 |
| GRF | RD | yes | `{wtkg > 77.112} & {cd40 > 441}` (86) | 8/8 | 4/4 finite | yes (0.2110) | 9.5 |

- `mr$log_scale` is TRUE for OR/RR and FALSE for RD, and `mr$measure` is the requested measure in every case.
- The DINA RD message comes from `.dina_assert_ratio_estimand()` (`R/forestsearch_helpers.R:1446-1460`, CRAN): "DINA's admission floor operates on the family link scale". Running DINA on RD would change that floor: a **method change in released code**. Hence the proposal to refuse it.
- The learner routes replay the native clinical stage through the same `.fs_mr_pieces()`, which sends binary outcomes to `.consistency_glm_pieces()` (`R/fs_mr_inference.R:61-73`). The 8 Dec learner replay check found no outcome-specific criterion ("No step is classified omitted", `development_experimental/learner_replay_check_2026-12-08/REPORT_fs_learner_replay_check_v01.md:179`). Its "different" items N2–N5 are outcome-generic. GRF's clinical floor switches scale by the same `log_scale` flag (`R/forestsearch_helpers.R:1765-1776`), so RD uses the identity floor.
- No fix is needed for the rows that run. Stage 1 adds tests: route runs, results complete, naive estimate equals the direct fit, the zero-perturbation selection equals the native selection, and DINA × RD is refused.

## S0.4 What the rev2 analyses call

fs-post-selection: `/home/larryleon/Documents/GitHub/fs-post-selection`, branch `main`, `HEAD` `ba48e44b83cc6cada643c854019640986bc9345e`, read with `git show` only.

| File | forestsearch calls | Arguments and result elements used |
|:--|:--|:--|
| `manuscript_rev2/analyses/gbsg_table3_S7_S9_2026-12-07_v01/gbsg_simulation_v03.qmd` | `library(forestsearch, lib.loc = "~/R/fs-mr-dev/44a7c2c40f02")` with a RemoteSha check (`:19-20,63-67`); `simulate_from_dgm()` (4 calls); `mr_exp_forestsearch_ci()` (`:182`, forest search only); `fs_ff_simultaneous(res, banks$star)` (`:222`) | Arguments at `:150-168`: `subgroup_method = "consistency"`, `sg_focus = "maxeffCons"`, `consistency_method = "resample"`, `hr.threshold = 0.90`, `hr.consistency = 0.80`, `pconsistency.threshold = 0.90`, digits 2, `n.min = 60`, `d0.min = d1.min = 10`, `maxk = 2`, `stop_threshold = NULL`; `mr_inference_args` gaussian / draws / seed / `include_complement = TRUE`; `calibration` with all three banks supplied. Results: `$intervals` (target, method, estimate, lower/upper one- and two-sided, reason, `observed_usable`, `observed_ij_source`, `usable_roots`, source), `$analysis$sg.harm`, `$calibration$family`, `$calibration$states` (`ij_sub_source`, `ij_comp_source`, `n_inner_sub`, `n_inner_comp`), `bank_origins`, `bank_sizes`; `fs_ff_simultaneous()$intervals` methods "Simultaneous" and "MR-simultaneous" |
| `manuscript_rev2/analyses/table4_gbsg_2026-12-08_v01/table4_gbsg_v01.qmd` | the same library (`:6,41-46`); `mr_exp_forestsearch_ci()` per method (`:129,174`); `fs_ff_simultaneous(result, star)` (`:237`); the enclosure's `make_banks` (`:209`) | Forest search as above with `hr.threshold = 1`, `hr.consistency = 1`; DINA `sg_focus = "eff"`, `dina_select_statistic = "effect"`; GRF `sg_focus = "eff"`, `grf_selection = "frontier"`, `grf_select_statistic = "effect"`, `grf_depth = 2`, `dmin.grf = 0` (`:100-106`). Results: `$intervals`, `$calibration$winner`, `$calibration$fit$beta_sub`, `$calibration$family`, `bank_origins`, `bank_sizes`, `seed` |

The binary route must deliver the same result elements under the same names. The forest-search changes F1–F8 keep the route's result shape unchanged, and the DINA and GRF results already have it (P2). The binary simulation's data generator (`simulate_from_glm_dgm()`, used by X6) is outside this task: the survival file calls `simulate_from_dgm()`.

## S0.5 Records the gates will use

| Record | Found |
|:--|:--|
| 7–8 Dec replay task and report | `dev/tasks/TASK_fs_exact_forest_replay_v03.md`; `development_experimental/forest_ci_fix_2026-12-07/REPORT_fs_exact_forest_replay_v01.md`. Its "Coverage of the native algorithm" table (`:186-205`) and Assertions A and B (`:114-123`) are the G1.2 template. Phase 3 tests: `tests/testthat/test-mr-exp-forest-exact.R` |
| Learner replay check (8 Dec) | `dev/tasks/TASK_fs_learner_replay_check_v01.md`; `development_experimental/learner_replay_check_2026-12-08/REPORT_fs_learner_replay_check_v01.md` |
| Development library | `~/R/fs-mr-dev/` holds `44a7c2c40f02/` and `d7273caf1919/`. `44a7c2c40f02/forestsearch/DESCRIPTION`: `RemoteType: xgit`, `RemoteUrl: file:///home/larryleon/Documents/GitHub/forestsearch`, `RemoteSha: 44a7c2c40f028534612192c371400cc0eb617ab6`, packaged 2026-12-08 07:32 UTC |
| Build command | `remotes::install_git(ref = "<sha>", dependencies = FALSE, upgrade = FALSE, build_vignettes = FALSE)` from the local repository, into `~/R/fs-mr-dev/<sha12>/` (`REPORT_fs_exact_forest_replay_v01.md:309-315`). Both rev2 files check `RemoteSha`, so a new build gets a new folder and a new `fs_sha` |
| Build `44a7c2c4` | In this repository's history on `experimental/mr-development` (2026-12-07, "Add Phase 3 tests for the exact forest replay"). `git log 44a7c2c4..3e0247c -- R inst` is empty: the code at the start ref equals the Table 4 build |
| Report folder | This repository keeps MR reports under `development_experimental/<topic>_<date>/`, not `dev/reports/`; this report follows that convention |

**G1.1 survival reference set (proposed).**

1. GBSG, Table 4 settings, all three methods (`gbsg_table4()` and `gbsg_forest_args()` in `test-mr-exp-forest-exact.R`), seed 8316951, banks observed 200 / outer 20 / inner 20.
2. GBSG, forest search with the `gbsg_simulation_v03` thresholds (0.90 / 0.80), supplied banks.
3. One simulated GBSG trial from the committed S4 pool if available locally, otherwise a second GBSG seed.

Saved: `$intervals`, `$calibration$winner`, `$calibration$family` (status table, tally, assertions), `$members`, `$calibration$fit` (`beta_sub`, `se_sub`, `Psi`), `fs_ff_simultaneous()$intervals`.

**G1.2 binary cases (proposed).**

1. ACTG175, D4 settings, OR, RR and RD (`adverse_outcome = TRUE`), plus RR with `adverse_outcome = FALSE`. Assertions A and B, and state-by-state agreement with the literal pipeline (F8) on 500 perturbed states per measure.
2. Synthetic edge cases with `helper-synthetic-dgm.R` data, small n:
   - an empty cell: an OR candidate at status 5, not in the family;
   - n0 or n1 < 3 in a candidate (needs `d0.min = d1.min = 0`): pieces NULL;
   - a non-converged fit: a log-binomial or identity-binomial at the boundary;
   - a candidate with an NA closed-form rate (native splitting fallback): the route refuses with class `mr_exp_forest_unreplayable` (D2);
   - a finite `m1.threshold` on GLM, which empties the family exactly as it does natively;
   - binary IRR/IRD, continuous and count: refused by name.

## Probe outputs

**P1** (`p1_native.R`, 142.6 s):

```
N = 1083  events y_neg = 430
==== measure OR  adverse TRUE ====
search: outcome_type = binary | estimator_fn null: FALSE | fast tag: TRUE | hr.threshold (received) = 0
yy == y_neg: TRUE | dd summary: 1 1083 | acall$event.name: "y_neg"
acall$hr.threshold = 1 acall$hr.consistency = 1 | acall effect.threshold = 1 consistency.threshold = 1
consistency stage: hr.threshold = 0 | hr.consistency = 1 | consistency_threshold = 0 | comparison_threshold = 0 | m1.threshold = Inf | estimator_fn null: FALSE | df cols: Y,Event,Treat,id,q1.0,q1.1
status table (native): 0:150 1:0 2:115 3:309 4:82 5:0 6:2424 7:160 | tallies agree: TRUE
effect-screen survivors: replay 160 native 160 | same set: TRUE
family (floor off) G = 2584 | HR column range: -1.729 1.277 | m1 all NA: TRUE
fs_ff_fit: finite subgroup coords 2584 of 2584 | complement finite 2584 | max |beta_sub - search HR col|: 0
search SE / sigma_D (fs_ff_fit) ratio range: 0.9635 0.998
native passers: 5 | selected: !{cd40 <= 380} & !{wtkg <= 86} | n selected: 72
Pcons from fs_ff_fit (comparison_threshold) identical to native: TRUE
family candidates whose consistency pieces are NULL (splitting fallback): 0
==== measure RR  adverse TRUE ====
status table (native): 0:150 1:0 2:115 3:309 4:82 5:0 6:2423 7:161 | tallies agree: TRUE
effect-screen survivors: replay 161 native 161 | same set: TRUE
fs_ff_fit: finite 2584 of 2584 | complement finite 2584 | max |beta_sub - search HR col|: 0
native passers: 4 | selected: !{cd40 <= 380} & !{wtkg <= 86} | n selected: 72
Pcons identical to native: TRUE | pieces NULL: 0 | method_used: log_binomial 2584
==== measure RD  adverse TRUE ====
acall$hr.threshold = 0 acall$hr.consistency = 0 | effect.threshold = 0 consistency.threshold = 0
status table (native): 0:150 1:0 2:115 3:309 4:82 5:0 6:2424 7:160 | tallies agree: TRUE
fs_ff_fit: finite 2584 of 2584 | complement finite 2584 | max |beta_sub - search HR col|: 0
native passers: 6 | selected: !{cd40 <= 380} & !{wtkg <= 86} | n selected: 72
Pcons identical to native: TRUE | pieces NULL: 0 | method_used: identity_binomial 2584
==== measure RR  adverse FALSE ====
status table (native): 0:150 1:0 2:115 3:309 4:82 5:0 6:161 7:2423 | tallies agree: TRUE
fs_ff_fit: finite 2584 of 2584 | complement finite 2584 | max |beta_sub - search HR col|: 0
native passers: 1269 | selected: {drugs} & {gender} | n selected: 104
Pcons identical to native: TRUE | pieces NULL: 0 | method_used: log_binomial 2584
```

(Lines identical across measures, such as the `filter_counts` names, are shown once. Full output was printed to the console. Settings: `effect/consistency` thresholds 1/1 for OR and RR and 0/0 for RD, J = 10 cuts on cd40 and wtkg, 12 covariates, `pconsistency.threshold = 0.90`.)

**P2** (`p2_learners.R`, 37.3 s): the S0.3 table.

## Post-conditions

| # | Result |
|:--|:--|
| P0.1 | **Pass.** Commits: `3b6d8fc9` (task copy) and this report's commit. Status clean after each. Nothing pushed |
| P0.2 | **Pass.** `git diff 3e0247c -- R inst tests NAMESPACE man DESCRIPTION` is empty |
| P0.3 | **Pass.** Probes 180 s in total (P1 142.6 s, under 42 s per measure; P2 37.3 s); within 5 min each and 30 min overall |

## Appendix: probe code

Scripts are in the session scratch directory, outside the repository; they are reproduced here.

`common.R`

```r
suppressMessages(devtools::load_all("/home/larryleon/Documents/GitHub/forestsearch", quiet = TRUE))
future::plan("sequential")
actg_binary <- function() {
  d <- speff2trial::ACTG175
  d <- d[d$arms %in% c(1, 3) & !is.na(d$cd420), ]
  d$treat <- as.integer(d$arms == 1)
  d$y_neg <- 1L - as.integer(d$cd420 > d$cd40)
  d$id <- seq_len(nrow(d)); rownames(d) <- NULL
  d
}
conf <- c("age", "preanti", "wtkg", "karnof", "cd40", "cd80",
          "hemo", "homo", "drugs", "race", "gender", "symptom")
base_args <- function(measure, adverse = TRUE) {
  list(outcome.name = "y_neg", treat.name = "treat", id.name = "id", is.RCT = TRUE,
       confounders.name = conf, conf.cont_jcuts = list(cd40 = 10, wtkg = 10),
       outcome_type = "binary", effect_measure = measure, adverse_outcome = adverse,
       n.min = 60, d0.min = 10, d1.min = 10, maxk = 2, stop_threshold = NULL,
       seedit = 8316951L, quiet = TRUE, consistency_method = "resample",
       pconsistency.threshold = 0.90, pconsistency.digits = 2,
       use_lasso = FALSE, use_grf = FALSE)
}
thresholds <- function(measure) switch(measure,
  OR = list(hr.threshold = 1.0, hr.consistency = 1.0),
  RR = list(hr.threshold = 1.0, hr.consistency = 1.0),
  RD = list(hr.threshold = 0.0, hr.consistency = 0.0))
```

`p1_native.R` (core). For each measure, it runs the native search through the route's own recorder (`mr_exp_exact_runtime()`) with `subgroup_method = "consistency"`, `sg_focus = "maxeffCons"` and `mr_inference = FALSE`. It then:

- prints the received settings;
- applies the route's `mr_exp_exact_enumerate()` and compares its tallies with `filter_counts` and its survivors with `hr.subgroups`;
- fits the floor-off family with `fs_ff_fit(spec = binary, measure)` and compares `beta_sub` with the search's HR column;
- rebuilds `Pcons` for the native passers from `fs_ff_fit` and `glm_resample_spec$comparison_threshold`;
- counts candidates whose `.consistency_glm_pieces()` is NULL;
- tabulates the search estimator's `method_used`.

`p2_learners.R` (core). For DINA (`sg_focus = "eff"`, `dina_select_statistic = "effect"`, `dina_args = list(seed = 8316951, n_folds = 2)`) and GRF (`sg_focus = "eff"`, `grf_selection = "frontier"`, `grf_select_statistic = "effect"`, `grf_depth = 2`, `dmin.grf = 0`), and for each measure, it calls `mr_exp_forestsearch_ci()`. The call uses `mr_inference_args = list(multiplier = "gaussian", draws = 200, seed = 8316951, include_complement = TRUE)`, `calibration = list(outer_draws = 20, inner_draws = 20, seed = 8316951)` and sequential `parallel_args`. The script then:

- prints `$intervals`;
- calls `fs_ff_simultaneous(result, star)` with a 20-draw N(0, 1) bank (seed 99);
- compares the naive selected estimate with `.consistency_glm_pieces()` on the selected rows.
