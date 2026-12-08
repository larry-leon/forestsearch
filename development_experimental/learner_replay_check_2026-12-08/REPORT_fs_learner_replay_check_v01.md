# REPORT: do the DINA and GRF routes replay their identifiers exactly? Read-only check (v01)

| | |
|:--|:--|
| Date | Tue 8 Dec 2026 |
| Task | `dev/tasks/TASK_fs_learner_replay_check_v01.md` (committed alone as `4de62753`) |
| Repository | forestsearch, branch `experimental/mr-development`, HEAD at start `b198de93` |
| Build | `~/R/fs-mr-dev/44a7c2c40f02`, `RemoteSha 44a7c2c40f028534612192c371400cc0eb617ab6`, loaded read-only and asserted in every run |
| Kind | Read-only diagnosis. No file under `R/`, `inst/`, `src/`, `tests/`, `man/`, nor `NAMESPACE`/`DESCRIPTION`, was changed. Nothing was fixed |
| Folder | `development_experimental/learner_replay_check_2026-12-08/` |

**Gate G0: PASS.**

- `pwd` and `git rev-parse --show-toplevel` are both `/home/larryleon/Documents/GitHub/forestsearch`.
- There are no tracked changes.
- The build records `RemoteSha 44a7c2c4…`.
- The task copy was committed alone.
- The package code has no difference between `44a7c2c4` and HEAD: `git diff 44a7c2c4 HEAD -- R inst src tests man NAMESPACE DESCRIPTION` is empty.

## Outcome

**Both routes meet the standard for the settings that produced Table 4 and Table S10.** After discovery, the replay's candidate set, admission criteria, ranking and tie order are the native clinical stage's own:

- **A (family):** no extras, no missing candidates, identical order and identical coefficients in every identified analysis.
- **B (zero perturbation):** the replay picks the native winner and admits exactly the native qualifying set.
- **C (perturbed states):** across 36,000 perturbed states, the replay never disagreed with the literal native clinical code.
- **D (winners outside the native set):** no perturbed winner falls outside the native clinical candidate set.

The differences found in the source (N1–N5 below) are not exercised by those settings:

- N1 needs missing data.
- N2 is refused by the route.
- N4 is exp() rounding.
- N5 belongs to the size-based foci (`maxSG`, `minSG`, `hrMaxSG`, `hrMinSG`/`eff*SG`), which Table 4 and S7 do not use. **N5 is a real difference for those foci, in released code.**

Counts are summed over analyses. "Identified" means the native identifier returned a subgroup; A–D apply only to those analyses (see "No identification" below). For B, the counts are analyses where the check holds, out of those checked. For C, "no-selection" counts states in which the replay, or the literal native rule, selected nothing.

### DINA

| case | analyses | errors | identified | checked | A extras | A missing | A order identical | A max abs beta diff | B winner | B literal zero | B admitted equal | C states | C disagreements | C no-selection (replay/native) | D winners | D outside native set |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| L1 | 1 | 0 | 1 | 1 | 0 | 0 | 1/1 | 0 | 1/1 | 1/1 | 1/1 | 1000 | 0 | 20/20 | 980 | 0 |
| L2 h10 | 10 | 0 | 3 | 3 | 0 | 0 | 3/3 | 0 | 3/3 | 3/3 | 3/3 | 3000 | 0 | 3/3 | 2997 | 0 |
| L2 h15 | 10 | 0 | 6 | 6 | 0 | 0 | 6/6 | 0 | 6/6 | 6/6 | 6/6 | 6000 | 0 | 454/454 | 5546 | 0 |
| L3 | 3 | 0 | 3 | 3 | 0 | 0 | 3/3 | 0 | 3/3 | 3/3 | 3/3 | 3000 | 0 | 1/1 | 2999 | 0 |
| **total** | 24 | 0 | 13 | 13 | 0 | 0 | 13/13 | 0 | 13/13 | 13/13 | 13/13 | 13000 | 0 | 478/478 | 12522 | 0 |

### GRF

| case | analyses | errors | identified | checked | A extras | A missing | A order identical | A max abs beta diff | B winner | B literal zero | B admitted equal | C states | C disagreements | C no-selection (replay/native) | D winners | D outside native set |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| L1 | 1 | 0 | 1 | 1 | 0 | 0 | 1/1 | 0 | 1/1 | 1/1 | 1/1 | 1000 | 0 | 0/0 | 1000 | 0 |
| L2 h10 | 10 | 0 | 10 | 10 | 0 | 0 | 10/10 | 0 | 10/10 | 10/10 | 10/10 | 10000 | 0 | 13/13 | 9987 | 0 |
| L2 h15 | 10 | 0 | 9 | 9 | 0 | 0 | 9/9 | 0 | 9/9 | 9/9 | 9/9 | 9000 | 0 | 5/5 | 8995 | 0 |
| L3 | 3 | 0 | 3 | 3 | 0 | 0 | 3/3 | 0 | 3/3 | 3/3 | 3/3 | 3000 | 0 | 1/1 | 2999 | 0 |
| **total** | 24 | 0 | 23 | 23 | 0 | 0 | 23/23 | 0 | 23/23 | 23/23 | 23/23 | 23000 | 0 | 19/19 | 22981 | 0 |

**No identification (12 of 48 analyses, all in L2).** These come from `results/L2_no_identification.csv`, produced by a scoped copy of native `forestsearch()` that records what each stage returns.

| Analyses | Where the native identifier stopped |
|:--|:--|
| 10 DINA (h10 10001–10005, 10008, 10010; h15 20001, 20006, 20008) | Discovery: no cut met `mean(τ̂) >= log(1)` with `n >= 60` (0 qualifying of about 4,600 searched). Fixed by design; no MR, no replay |
| 1 DINA (h15 20010) | Clinical floor: 43 τ̂-qualifying cuts, all scored, none with `β̂ >= 0` (maximum −0.0093) |
| 1 GRF (h15 20001) | Clinical floor: the DR gate passed (766 candidates), all scored, none with `β̂ >= 0` (maximum −0.040) |

In every case the route returns the native rows with "The native identifier selected no subgroup." and does not calibrate (`R/mr_exp_forestsearch_ci.R:124-132`). This matches Phase 1 step 6.

**Wall-clock.**

| Run | Analyses | Workers | Wall-clock |
|:--|:--|:--|:--|
| L1 | 2 | 2 (states sequential within an analysis) | 631.6 s |
| L3 | 6 | 6 | 12.2 s |
| L2, first attempt | 40 | 8 | stopped after about 15 min at Larry's request, before it wrote anything; no output kept |
| L2 | 40 | 40 analyses at once, each splitting its 1,000 states over 3 forks (at most 120 processes) | 268.4 s |
| No-identification diagnosis | 12 | 12 | under 30 s |

The spec capped the task at 8 workers. Larry lifted the cap in chat during the run because the machine was otherwise idle, so the final L2 run used up to 120 processes. The worker counts change only where each state is evaluated, not what is computed. Every state is generated from a per-analysis seed, and the bank does not depend on the worker layout. The cost is dominated by GRF, whose literal native clinical stage re-scores 750–860 candidates in each of 1,000 states.

## How the checks were made

- **Native run and replay objects.** The script calls the route's own engine functions: `environment(mr_exp_forestsearch_ci)$mr_exp_native_reference()`, `mr_exp_native_calibration_fit()` and `mr_exp_native_learner_selector()`.
  - The native identifier and native MR therefore run exactly as the route runs them.
  - The replay's family, coefficients `beta_sub`, influence matrix `Psi` and selector are the objects the route itself would calibrate with.
  - The route's 1,000 × 500 calibration was not run, because the checks need none of it.
  - The settings are Table 4's (DINA, GRF), the v03 trial generation (L2), and S7's generator and settings (L3), all as written in `check.R`.
- **The native clinical stage's evaluated set (A, B).** This is the stored candidate table `out_sg$candidates` (DINA `sg`, GRF `grf_res`). The native clinical stage writes `sel_effect` into that table for every row it scored. Each row's membership is rebuilt with the native stage's own membership code, and the comparison is by membership.
- **Check C.**
  - States: `beta_sub + crossprod(Psi, xi)`, with `xi` an n × 1,000 Gaussian bank (L'Ecuyer-CMRG, one seed per analysis: 8316951 for L1, `1026120700 + id` for L2, `681203 + gap index` for L3).
  - Replay selection: the route's selector applied to those states.
  - Literal native rule: the installed `.dina_reselect_on_effect()` / `.grf_reselect_on_effect()`, run as scoped copies, with discovery held at its observed outcome (the stored table, admission object and focus). The copy's only additions are an `.fs_mr_pieces()` that returns the perturbed coefficient of the membership it receives, and a cache of the native membership functions keyed by the exact definition. Every admission, floor and ranking line is the native code.
  - As a control, the same literal path run at the observed coefficients recovers the native winner in every analysis ("B literal zero").
- **Check D.** This counts the replay's perturbed winners whose membership is not in the native clinical stage's evaluated set.

## Phase 1: the native identifier, step by step, against the replay

Classifications: **exact** = replayed identically; **fixed by design** = discovery, held at its observed outcome; **omitted** = a native criterion the replay does not apply; **different** = applied, but not identically.

"Replay" means everything the route uses after the native run, in order:

1. The route runs the installed native `forestsearch()` with native MR, capturing the arguments of `.fs_apply_mr()` and the output of `.fs_mr_assemble()` (`inst/mr-exp/mr_exp_native_reference.R:5-81`, called from `R/mr_exp_forestsearch_ci.R:98-114`).
2. It rebuilds the clinical fit from that captured family (`inst/mr-exp/mr_exp_native_calibration.R:28-58`).
3. It builds a selector (`mr_exp_native_learner_selector()`, `:63-92`) and applies it to every state `beta + crossprod(Psi, xi)` (`inst/mr-exp/mr_exp_blocked_calibration.R:85-107`).
4. It refuses if the zero-perturbation reselection does not recover the native subgroup (`mr_exp_native_calibration.R:127-136`).

The MR family itself is built inside native `forestsearch()`, by `.fs_mr_family_from_table()` (`R/fs_mr_inference_methods.R:42-69`), at `R/forestsearch_main.R:2955-2956` (DINA) and `:3140-3141` (GRF).

**Released or experimental.** The native identifiers, `.fs_mr_family_from_table()`, `.fs_apply_mr()`, `fs_mr_inference()`, `.fs_mr_assemble()`, `.fs_mr_select()` and `.fs_resolve_admission()` are all in tag `v0.5.0`. The files that hold them are byte-identical between `v0.5.0` and `44a7c2c4`: `git diff v0.5.0 44a7c2c4` is empty for `R/forestsearch_helpers.R`, `R/forestsearch_main.R`, `R/fs_mr_inference.R`, `R/fs_mr_inference_methods.R`, `R/dina_subgroup.R`, `R/grf_main.R`, `R/grf_subgroup_labels.R`, `R/subgroup_consistency_helpers.R` and `R/consistency_resample.R`. The replay engine is experimental: `R/mr_exp_*.R` and `inst/mr-exp/*` do not exist in `v0.5.0` (`git ls-tree v0.5.0` lists none of them).

**Settings.** These are Table 4's, from `table4_gbsg_v01.qmd`, chunk `settings`:

- Common: `n.min = 60`, `hr.threshold = 1`, `d0.min = d1.min = 10`, `maxk = 2`.
- DINA: `sg_focus = "eff"`, `dina_select_statistic = "effect"`.
- GRF: `sg_focus = "eff"`, `grf_selection = "frontier"`, `grf_select_statistic = "effect"`, `grf_depth = 2`, `dmin.grf = 0`.
- MR: Gaussian multipliers, 5,000 draws, `include_complement = TRUE`.

How these settings resolve:

- `"eff"` normalizes to `"hr"`. On the native side, DINA ranks with `order(-eff, idx)` and GRF uses frontier rule `"eff"` (`R/forestsearch_main.R:3032-3041`). On the MR side, the reselection rule is `"maxeff"` (`R/fs_mr_inference_methods.R:85-107`).
- The admission set is the effect floor only: `.fs_admission_applies()` returns `effect = TRUE, consistency = FALSE` for `dina`/`grf` (`R/forestsearch_helpers.R:2437-2438`). The floor value is `threshold_config$screening = log(hr.threshold) = 0` (`R/forestsearch_main.R:2583`, `:2641-2645`; `R/forestsearch_helpers.R:2500`).

### DINA

| # | Step | Native code (file:line) | Replay (file:line) | Class |
|:--|:--|:--|:--|:--|
| 1 | Discovery: DINA fit and τ̂ | `dina()` fit (`R/forestsearch_helpers.R:1531-1538`); per-subject `tau_hat = tau_sign * (b0 + X b)` (`R/dina_subgroup.R:438`) | captured once, not re-run | fixed by design |
| 1b | Discovery: qualifying family | depth-1 cuts at every unique value, `<=`/`>=` (`R/dina_subgroup.R:739-762`); depth-2 pairs on the quantile grid (`:820-922`); a row qualifies if `n_S >= n_min` (`:749`, `:888`, inclusive) and `mean(tau_hat[S]) >= m_diff` (`:752`, `:891`, inclusive), with `m_diff = log(hr.threshold)` (`R/forestsearch_helpers.R:1528-1529`) | the qualifying table is held at its observed value | fixed by design |
| 1c | Discovery gate | no qualifying row: `found = FALSE` (`R/dina_subgroup.R:483-512`); no subgroup, MR skipped (`R/forestsearch_main.R:2919-2928`) | n/a: the route returns native rows with the reason (`R/mr_exp_forestsearch_ci.R:124-132`) | fixed by design |
| 2 | Candidate set entering the clinical stage | every row of `sg$candidates` (`R/dina_subgroup.R:631-638`), in insertion order, re-scored by `.dina_reselect_on_effect()` (`R/forestsearch_helpers.R:1204-1327`, called at `:1611-1624`) | `.fs_mr_family_from_table(df.est, dsel$candidates, op_right = ">=", n_min = n.min)` (`R/forestsearch_main.R:2955-2956`; released); then `.fs_mr_assemble()` (`R/fs_mr_inference.R:88-105`); the replay fit keeps the assembled columns (`inst/mr-exp/mr_exp_native_calibration.R:28-58`; experimental) | exact |
| 3a | Minimum size | native clinical stage has no `n_min` test of its own; every row already has `n_S >= n_min` from discovery (step 1b) | `length(mem) >= n_min` (`R/fs_mr_inference_methods.R:60`), inclusive, with the same membership: a no-op | exact |
| 3b | Per-arm event minima | none: `d0.min`/`d1.min` are not passed to `.forestsearch_dina_select()` (`R/forestsearch_main.R:2856-2873`); the only event rule is the Cox fit's `sum(event) >= 2` (`R/consistency_resample.R:62`) | none; the same `.fs_mr_pieces()`/`.consistency_cox_pieces()` | exact (both absent) |
| 3c | Prevalence / redundancy | none; rows with identical membership stay as separate rows | none; distinct labels, so duplicates stay as separate columns in the same order | exact |
| 3d | Existence and fit | `length(mem) < 6` → skip; `.fs_mr_pieces()` NULL or non-finite `beta_hat` → skip (`R/forestsearch_helpers.R:1241-1244`). `.consistency_cox_pieces()` returns NULL when there are fewer than 2 events, coxph fails, or `beta_hat`/`sigma_D` is non-finite or `sigma_D <= 0` (`R/consistency_resample.R:62-87`) | `length(idx) < 6` → skip; NULL or `length(dfbeta) != length(idx)` → skip (`R/fs_mr_inference.R:95-97`); route refuses if any kept coefficient is non-finite (`mr_exp_native_calibration.R:130-131`) | exact on complete data. See note N1 |
| 3e | Clinical effect floor | `eff_link >= admission$effect_floor`, inclusive, link scale (`R/forestsearch_helpers.R:1259-1261`) | `maxeff`: winner set to NA when `beta < floor`, i.e. admitted iff `>=` (`mr_exp_native_calibration.R:74`); other rules use `which(value >= floor)` (`:83`); native MR `which(bs >= t_g)` (`R/fs_mr_inference.R:678-680`) | exact |
| 3f | Other screens | effect re-ranking runs only when `select_statistic = "effect"` and a τ̂ winner exists (`R/forestsearch_helpers.R:1611-1612`); MR refuses `select_statistic = "dina"` (`.validate_mr_configuration()`, `:2088ff`) | n/a | exact |
| 3g | Native fallbacks | no scorable row → the τ̂ winner stands (`R/forestsearch_helpers.R:1251-1252`); an error → the τ̂ winner stands (`:1623`) | always ranks on β̂; at the observed data a fallback fails the zero-perturbation check and the route refuses (`mr_exp_native_calibration.R:134-136`); scorability does not depend on the state, so no fallback can occur in a perturbed state | different, refused where it would bite (N2) |
| 4 | Full-cohort candidate | qualifies when `x <= max(x)` or `x >= min(x)` meets the floor; no `n − 1` cap in `dina_subgroup()`; it can be selected | kept in the family and selectable; its complement is empty, so the complement column is NA (`mr_exp_native_calibration.R:44-51`; native MR skips it at `R/fs_mr_inference.R:803`) | exact for selection (N3) |
| 5 | Ranking and ties | `"hr"`: `ok[order(-exp(eff_link)[ok], ok)][1]`, first row on ties (`R/forestsearch_helpers.R:1281-1286`, `:1300`) | `max.col(t(beta), ties.method = "first")` on the link scale, column order equal to row order (`mr_exp_native_calibration.R:69-79`) | exact up to exp() rounding (N4) |
| 5b | Ranking, other foci (setting-dependent) | `maxSG`: `order(-sz, -eff, idx)`; `minSG`: `order(sz, -eff, idx)`; `hrMaxSG`/`hrMinSG`: `order(-band, ∓sz, -eff, idx)` (`R/forestsearch_helpers.R:1283-1299`) | delegates to `.fs_mr_select()` (`mr_exp_native_calibration.R:80-91`): `passers[which.max(sizes)]` etc. (`R/fs_mr_inference.R:168-175`); size ties go to the first column, not the larger effect; an empty band falls back to all passers (`:165`) | different (N5), not exercised by Table 4 |
| 6 | No identification | admitted set empty → `found = FALSE` → no subgroup (`R/forestsearch_helpers.R:1263-1274`, `:1649-1657`) | state winner NA (`mr_exp_native_calibration.R:74`) → "no parent selection", excluded from roots (`:257`); native MR drops that draw (`R/fs_mr_inference.R:709-710`, `:736`) | exact |

### GRF

| # | Step | Native code (file:line) | Replay (file:line) | Class |
|:--|:--|:--|:--|:--|
| 1 | Discovery: forest and DR scores | causal survival forest (`R/grf_main.R:255`), `policytree::double_robust_scores()` (`:264`); GLM analogue in `R/grf_subg_harm_glm.R` | captured once | fixed by design |
| 1b | Discovery: candidate family | `.grf_dr_candidates()`: quantile cuts at 0.1..0.9, `<=` / `>` (`R/grf_subgroup_labels.R:258-280`); `.grf_dr_candidates_d2()`: pairs at 0.2..0.8 (`:284-313`); kept if `n_min <= nS <= n − 1` (`:269`, `:302`). The table passed on is the whole DR family `.mr_candidates` (`R/grf_main.R:272-279`, `:334`; GLM `R/grf_subg_harm_glm.R:505-512`), not frontier-restricted and not filtered by DR effect | held at its observed value | fixed by design |
| 1c | Global discovery gate | `.grf_frontier_select(cand, dmin = dmin.grf, rule = frontier_rule, ...)` on the DR effect; NULL → null result, no subgroup (`R/grf_main.R:287-306`; GLM `R/grf_subg_harm_glm.R:525-553`); data sufficiency `validate_grf_data()` (`R/grf_main.R:237`) | held at its observed value | fixed by design |
| 2 | Candidate set entering the clinical stage | all rows of `grf_res$candidates`, re-scored by `.grf_reselect_on_effect()` (`R/forestsearch_helpers.R:1727-1799`, called at `:1913-1927`) | `.fs_mr_family_from_table(df.est, gsel$candidates, op_right = ">", n_min = n.min)` (`R/forestsearch_main.R:3140-3141`; released); `.fs_mr_assemble()`; replay fit (experimental) | exact |
| 2b | Membership operator | `.grf_sg_def_from_candidate()`: `"left"` → `<=`, else `>`, then `.grf_simplify_conjunction()` (`R/grf_subgroup_labels.R:402-421`); `.grf_evaluate_subgroup()` (`:208-237`) | `op_right = ">"`, unsimplified conjunction, same `.grf_evaluate_subgroup()` (`R/fs_mr_inference_methods.R:26-30`) | exact (membership identical in check A) |
| 3a | Minimum size | from discovery `nS >= n_min` (inclusive) and `<= n − 1`; clinical stage `length(mem) < 6` → skip (`R/forestsearch_helpers.R:1754`) | `>= n_min` (no-op), `< 6` → skip | exact |
| 3b | Per-arm event minima | none (not passed, `R/forestsearch_main.R:3042-3062`); Cox `sum(event) >= 2` only | none; same pieces | exact (both absent) |
| 3c | Prevalence / redundancy | none; duplicate memberships kept | none; kept in order | exact |
| 3d | Existence and fit | `< 6` or NULL / non-finite `beta_hat` → skip (`R/forestsearch_helpers.R:1754-1757`) | as DINA 3d | exact on complete data (N1) |
| 3e | Clinical effect floor | `cand_hr$effect = exp(eff_link) >= exp(effect_floor)` on the natural scale (`R/forestsearch_helpers.R:1766-1776`, `R/grf_subgroup_labels.R:361`), inclusive; identity scale for MD | `beta >= floor` on the link scale, inclusive | different in scale only, measure-zero (N4) |
| 3f | Other screens | `cand_hr <- cand_hr[is.finite(effect), ]` (`R/forestsearch_helpers.R:1767`); effect re-ranking only for `frontier` + `effect` (`:1913-1916`); MR refuses tree / DR ranking (`.validate_mr_configuration()`) | n/a | exact |
| 3g | Native fallbacks | nothing scorable → DR winner stands (`R/forestsearch_helpers.R:1762`); error → DR winner stands (`:1927`) | as DINA 3g | different, refused where it would bite (N2) |
| 4 | Full-cohort candidate | excluded by `nS <= n − 1` (`R/grf_subgroup_labels.R:269`, `:302`) | not in the family | n/a |
| 5 | Ranking and ties | rule `"eff"`: `elig[which.max(elig$effect), ]` on the natural scale, first row on ties (`R/grf_subgroup_labels.R:367-368`) | `max.col(..., "first")` on the link scale, same order | exact up to exp() rounding (N4) |
| 5b | Ranking, other foci (setting-dependent) | `maxSG`/`minSG`: `which.max`/`which.min(size)`, first row; `effMaxSG`/`effMinSG`: band, then `which.max`/`which.min(size)`; **an empty band returns no subgroup** (`R/grf_subgroup_labels.R:363-392`) | `.fs_mr_select()`: same first-index ties; **an empty band falls back to all passers** (`R/fs_mr_inference.R:165`) | exact for `maxSG`/`minSG`; different for `eff*SG` with an empty band (N5), not exercised by Table 4 |
| 6 | No identification | gate NULL (1c) or admitted set empty → `sg_def <- NULL` → `found = FALSE` (`R/forestsearch_helpers.R:1782-1793`, `:1940-1978`) | state winner NA → excluded (as DINA 6) | exact |

### Notes on the steps not classified "exact"

- **N1. dfbeta length (both routes; released code).** `.fs_mr_assemble()` drops a candidate when `length(pc$dfbeta) != length(idx)` (`R/fs_mr_inference.R:97`). The native clinical stage does not test this. The two can differ only when the clinical fit silently drops rows, that is, missing outcome, treatment or adjustment covariates inside a candidate (coxph/glm `na.omit`). All data here are complete, and the check counts confirm it (no native row lacked a replay column). Not reachable in Table 4 or S7.
- **N2. Native fallbacks (both routes; released native, experimental refusal).** When no candidate can be scored, or re-ranking errors, the native code keeps the learner's own winner (τ̂ or the DR score), so the identifier then ranks on a statistic MR does not replay. The replay does not implement this branch. It is still covered by the route's standard, because at the observed data the zero-perturbation reselection then fails to recover the native subgroup, and the route refuses (`mr_exp_native_calibration.R:134-136`). In perturbed states the branch cannot fire: whether a candidate can be scored depends on the data, not the state. No refusal of this kind occurred in any analysis here.
- **N3. Full-cohort DINA candidate (selection exact; consequence for the complement target).** In L3 every DINA analysis carried 8 full-cohort rules (`X1 <= 1`, `X1 >= 0`, and so on). Native and replay both keep them and both may select them. None was selected in any perturbed state here. A state that selects one has no complement; the replay records "unavailable parent target" for the complement root (`mr_exp_native_calibration.R:256`), and native MR drops that draw from the complement terms (`R/fs_mr_inference.R:803`, `:811-817`). This is a property of the complement target, not of selection.
- **N4. Natural-scale vs link-scale comparisons (released native vs experimental replay).** Both differences reduce to exp() rounding: two link values that exp() maps to the same double, or a link value within about 1e−16 of the floor.
  - Native DINA ranks on `exp(eff_link)` and native GRF compares and ranks on `exp(eff_link)` against `exp(floor)`; the replay uses the link scale.
  - exp() is monotone non-decreasing in double precision, so the two can disagree only in those rounding cases. That event has probability zero under continuous perturbation, and it did not occur in any of the states below.
  - For the identity scale (S7, MD), the two scales coincide.
- **N5. Ties and empty bands under the size-based foci (setting-dependent; released `.fs_mr_select()`, which the replay delegates to).** None of these is used by Table 4 (`"eff"`) or S7 (`"maxeff"`), so none was exercised here.
  - DINA `maxSG`, `minSG`, `hrMaxSG`, `hrMinSG`: on a size tie, native DINA takes the larger effect (`order(-sz, -eff, idx)`), while `.fs_mr_select()` takes the first column (`which.max(sizes)`). Size ties between different memberships are ordinary in these families.
  - GRF `effMaxSG`/`effMinSG`: when the band is empty (possible only on the identity scale, with a negative maximum effect), the native frontier returns no subgroup, while `.fs_mr_select()` falls back to all passers.


## Every "omitted" or "different" step: effect on A–D, and where the code lives

No step is classified "omitted". Every native clinical criterion has a counterpart in the replay. The steps classified "different" are below.

| Step | Routes | Effect on A–D here | Code responsible | Reached by Table 4 / S7 settings? |
|:--|:--|:--|:--|:--|
| N1. dfbeta-length drop in `.fs_mr_assemble()` | both | none (A missing = 0 everywhere) | released (`R/fs_mr_inference.R:97`) | only with missing data inside a candidate; GBSG and both DGMs are complete |
| N2. Native fallback to the learner's own winner | both | none (no refusal of this kind occurred) | native: released (`R/forestsearch_helpers.R:1251-1252`, `:1623`, `:1762`, `:1927`); refusal: experimental (`inst/mr-exp/mr_exp_native_calibration.R:134-136`) | refused at the observed data; cannot occur in perturbed states |
| N4. Natural-scale vs link-scale floor and ranking | DINA ranking; GRF floor and ranking | none (0 disagreements in 36,000 states) | native: released; replay: experimental (`inst/mr-exp/mr_exp_native_calibration.R:69-79`) | yes, but disagreement requires exp() to merge two doubles (probability zero) |
| N5. Ties and empty bands under the size-based foci | DINA `maxSG`, `minSG`, `hrMaxSG`, `hrMinSG`; GRF `effMaxSG`/`effMinSG` | not measured: settings not used | released `.fs_mr_select()` (`R/fs_mr_inference.R:165`, `:168-175`), to which the replay delegates (`inst/mr-exp/mr_exp_native_calibration.R:80-91`) | no |

## Plain-language reading

**DINA route.** It meets the standard for Table 4 and S7.

- Discovery stays fixed by design: the DINA fit, τ̂, and the τ̂-qualified family with its inclusive `n_min` and `m_diff` tests.
- Everything after discovery is the native code's own, in the native order:
  - the family is the τ̂-qualifying table, in the native row order, with duplicates and full-cohort rules kept;
  - the `< 6` and fit-existence rules are the same;
  - the floor is `β̂ >= log(hr.threshold)`, inclusive, on the link scale;
  - the ranking is effect argmax with first-row ties.
- The full-cohort rules in S7 are kept and selectable on both sides. They were never selected in a perturbed state here.

**GRF route.** It meets the standard for Table 4 and S7.

- Discovery stays fixed by design: the forest, the DR family, and the DR frontier gate with `dmin.grf`.
- The clinical stage re-ranks the whole DR family, not just the frontier, and the MR family is that whole DR family.
- The membership operator (`>` on the right) matches.
- The floor and the ranking match, apart from the natural-vs-link scale (N4), which can only matter through exp() rounding.

**What would have to change for the standard to hold in other settings (not done; fixing is not authorized):**

1. **N5, size-based foci.**
   - DINA: either `.fs_mr_select()` would break size ties on effect, as native DINA does (`order(-sz, -eff, idx)`), or the route would refuse `maxSG`, `minSG`, `hrMaxSG` and `hrMinSG` for DINA.
   - GRF `effMaxSG`/`effMinSG`: the replay would need native GRF's "empty band → no subgroup", or a refusal when the band can be empty (identity scale with a negative maximum).
   - The ratio scales, and the foci used here, are unaffected.
2. **N1 (optional hardening).** The route could refuse when any candidate's clinical fit drops rows (missing data), or the native clinical stage could apply the same dfbeta-length rule.
3. **N4 (cosmetic).** Comparing on the native scale (exp for ratio measures) in the replay's `maxeff` selector would make the equality literal rather than measure-zero.

## What could not be checked, and why

- **A–D for the 12 analyses with no native identification.** There is no observed selection, so there is no replay to compare; the route does not calibrate. Where each stopped is shown above.
- **N5 on data.** The size-based foci are not Table 4's or S7's settings. The difference is established from source only.
- **N1 on data.** All data sets here are complete, so the dfbeta-length rule never fired.
- **The GRF policy-tree mode and DINA's native τ̂ ranking.** MR refuses them (`.validate_mr_configuration()`), so there is no replay to check.
- **The route's calibration quantiles and intervals.** These are outside scope. The selector checked here is the one the calibration applies to every outer and inner state.
- **L3 coverage.** L3 is one replicate per gap (replicate 1, the S7 campaign's own data stream), not the 10,000 behind Table S10.

## Side issues (flagged, not acted on)

1. The S7 text (`manuscript.qmd`, §S7.1) refers to the "software label `maxeffCons`" for the learners. The generator that produced S7 (`development_experimental/learner_table1_2026-12-03/trial.R:22`) passes `sg_focus = "maxeff"`. On the DINA and GRF paths both map to the same effect argmax, both natively and in MR, so the results are unaffected; only the wording differs.
2. DINA's discovered family varies widely across L2 trials, from 1 candidate (h15 20003) to 904 (h10 10009). In h15 20003 the single candidate fails the floor in 213 of 1,000 perturbed states. This is consistent with the design; it is noted because it governs how much of the selection event MR can see.
3. N5 is the only difference with practical reach. It lives in released `.fs_mr_select()` and so also affects native MR's own reselection for those foci, not only the experimental route.

## Files

| File | Content |
|:--|:--|
| `check.R` | The checks (A–D) for one case: `L1`, `L2`, `L3` or `probe` |
| `diag_noid.R` | Where native identification stopped, for the L2 analyses with no subgroup |
| `summarize.R` | Outcome tables from the result CSVs |
| `results/L1_summary.csv`, `results/L2_summary.csv`, `results/L3_summary.csv` | One row per analysis: every count above, timings |
| `results/all_analyses.csv`, `results/outcome_tables.md`, `results/per_analysis.md` | Combined tables |
| `results/L2_no_identification.csv` | The stage diagnosis |
| `results/*_timing.txt`, `results/*_run.log` | Wall-clock, build and logs |

No `*_disagreements.csv` was written: there were no disagreements.

### Per-analysis detail

| stratum | analysis | native_n_selected | replay_family | replay_family_unique | native_evaluated | B_admitted_native | C_replay_distinct_winners | C_replay_none | replay_full_cohort | C_replay_winner_full_cohort | C_disagreements | seconds |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| L1 | gbsg_DINA | 89 | 30 | 23 | 30 | 8 | 17 | 20 | 0 | 0 | 0 | 18.740 |
| L1 | gbsg_GRF | 82 | 858 | 772 | 858 | 55 | 80 | 0 | 0 | 0 | 0 | 631.545 |
| L2 h10 | h10_10001_DINA | 0 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.393 |
| L2 h10 | h10_10001_GRF | 65 | 784 | 696 | 784 | 8 | 75 | 1 | 0 | 0 | 0 | 264.559 |
| L2 h10 | h10_10002_DINA | 0 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.393 |
| L2 h10 | h10_10002_GRF | 74 | 774 | 688 | 774 | 24 | 83 | 0 | 0 | 0 | 0 | 258.230 |
| L2 h10 | h10_10003_DINA | 0 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.402 |
| L2 h10 | h10_10003_GRF | 63 | 784 | 698 | 784 | 3 | 95 | 4 | 0 | 0 | 0 | 265.113 |
| L2 h10 | h10_10004_DINA | 0 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.390 |
| L2 h10 | h10_10004_GRF | 95 | 766 | 680 | 766 | 98 | 46 | 0 | 0 | 0 | 0 | 266.137 |
| L2 h10 | h10_10005_DINA | 0 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.405 |
| L2 h10 | h10_10005_GRF | 63 | 771 | 685 | 771 | 7 | 60 | 6 | 0 | 0 | 0 | 259.342 |
| L2 h10 | h10_10006_DINA | 94 | 246 | 227 | 246 | 162 | 54 | 3 | 0 | 0 | 0 | 56.241 |
| L2 h10 | h10_10006_GRF | 93 | 771 | 683 | 771 | 42 | 64 | 2 | 0 | 0 | 0 | 256.788 |
| L2 h10 | h10_10007_DINA | 76 | 132 | 120 | 132 | 83 | 46 | 0 | 0 | 0 | 0 | 33.346 |
| L2 h10 | h10_10007_GRF | 64 | 771 | 683 | 771 | 96 | 61 | 0 | 0 | 0 | 0 | 259.452 |
| L2 h10 | h10_10008_DINA | 0 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.395 |
| L2 h10 | h10_10008_GRF | 62 | 773 | 687 | 773 | 24 | 72 | 0 | 0 | 0 | 0 | 267.653 |
| L2 h10 | h10_10009_DINA | 71 | 904 | 807 | 904 | 364 | 73 | 0 | 0 | 0 | 0 | 224.538 |
| L2 h10 | h10_10009_GRF | 104 | 772 | 684 | 772 | 108 | 88 | 0 | 0 | 0 | 0 | 257.542 |
| L2 h10 | h10_10010_DINA | 0 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.410 |
| L2 h10 | h10_10010_GRF | 68 | 779 | 691 | 779 | 15 | 71 | 0 | 0 | 0 | 0 | 265.438 |
| L2 h15 | h15_20001_DINA | 0 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.416 |
| L2 h15 | h15_20001_GRF | 0 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 3.774 |
| L2 h15 | h15_20002_DINA | 66 | 246 | 225 | 246 | 116 | 39 | 0 | 0 | 0 | 0 | 62.154 |
| L2 h15 | h15_20002_GRF | 92 | 775 | 687 | 775 | 44 | 63 | 1 | 0 | 0 | 0 | 260.943 |
| L2 h15 | h15_20003_DINA | 61 | 1 | 1 | 1 | 1 | 1 | 213 | 0 | 0 | 0 | 1.113 |
| L2 h15 | h15_20003_GRF | 61 | 775 | 688 | 775 | 26 | 62 | 0 | 0 | 0 | 0 | 255.592 |
| L2 h15 | h15_20004_DINA | 65 | 11 | 11 | 11 | 6 | 8 | 27 | 0 | 0 | 0 | 3.276 |
| L2 h15 | h15_20004_GRF | 61 | 777 | 689 | 777 | 70 | 70 | 0 | 0 | 0 | 0 | 263.127 |
| L2 h15 | h15_20005_DINA | 67 | 7 | 7 | 7 | 5 | 7 | 182 | 0 | 0 | 0 | 2.448 |
| L2 h15 | h15_20005_GRF | 74 | 769 | 682 | 769 | 92 | 31 | 0 | 0 | 0 | 0 | 257.493 |
| L2 h15 | h15_20006_DINA | 0 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.425 |
| L2 h15 | h15_20006_GRF | 61 | 764 | 676 | 764 | 9 | 73 | 0 | 0 | 0 | 0 | 261.088 |
| L2 h15 | h15_20007_DINA | 68 | 73 | 66 | 73 | 69 | 37 | 1 | 0 | 0 | 0 | 16.896 |
| L2 h15 | h15_20007_GRF | 79 | 768 | 680 | 768 | 200 | 75 | 0 | 0 | 0 | 0 | 257.191 |
| L2 h15 | h15_20008_DINA | 0 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.415 |
| L2 h15 | h15_20008_GRF | 60 | 769 | 681 | 769 | 4 | 74 | 4 | 0 | 0 | 0 | 255.394 |
| L2 h15 | h15_20009_DINA | 62 | 13 | 13 | 13 | 6 | 12 | 31 | 0 | 0 | 0 | 3.654 |
| L2 h15 | h15_20009_GRF | 80 | 769 | 681 | 769 | 34 | 80 | 0 | 0 | 0 | 0 | 257.003 |
| L2 h15 | h15_20010_DINA | 0 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.576 |
| L2 h15 | h15_20010_GRF | 64 | 772 | 683 | 772 | 26 | 68 | 0 | 0 | 0 | 0 | 256.586 |
| L3 | S7_k-1_rep1_DINA | 80 | 22 | 7 | 22 | 22 | 6 | 0 | 8 | 0 | 0 | 12.038 |
| L3 | S7_k-1_rep1_GRF | 80 | 8 | 6 | 8 | 8 | 6 | 0 | 0 | 0 | 0 | 6.685 |
| L3 | S7_k+0_rep1_DINA | 60 | 22 | 7 | 22 | 22 | 6 | 1 | 8 | 0 | 0 | 11.912 |
| L3 | S7_k+0_rep1_GRF | 60 | 8 | 6 | 8 | 8 | 6 | 1 | 0 | 0 | 0 | 6.542 |
| L3 | S7_k+1_rep1_DINA | 60 | 22 | 7 | 22 | 22 | 4 | 0 | 8 | 0 | 0 | 12.148 |
| L3 | S7_k+1_rep1_GRF | 60 | 8 | 6 | 8 | 8 | 4 | 0 | 0 | 0 | 0 | 6.551 |

