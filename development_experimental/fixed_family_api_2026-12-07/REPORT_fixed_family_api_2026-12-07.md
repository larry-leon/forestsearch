# Fixed-family MR functions F1–F7: report

| | |
|:--|:--|
| Date | Mon 7 Dec 2026 |
| Branch | `experimental/mr-development`, base `8f739e7b` |
| Task | `dev/tasks/TASK_fs_mr_fixed_family_F1-F7_2026-12-07.md` (inputs committed alone in `ddb1a494`) |
| Specification | `dev/tasks/REQUIREMENTS_fs_mr_branch_2026-12-07_v03.md`, definitions from `dev/tasks/manuscript_2026-12-06_v15.qmd` |
| Outcome | G0, G1, G2 and G3 passed. 31 of 31 acceptance checks passed, plus one extra smoke check. Committed locally, not pushed |

## Gates

- **G0.** The branch was `experimental/mr-development` and HEAD was `8f739e7b342f3b23c6f15373c48332f03281b5e5`. `git status` showed only the two untracked `forest_v02` files. The three inputs were copied byte for byte (`cmp`) and committed alone as `ddb1a494`.
- **G1.** Every row of v03 §2 matches the source at `8f739e7b`. Specifically:
  - `fs_mr_inference` 671–677: the screen's `z` uses `.fs_pcons_eff(p_star, digits)`, so the threshold is rounded.
  - `mr_exp_blocked_calibration.R` 69–83: `mr_exp_replay_select`, which requires one index or NA per column.
  - Line 145: the worker reaches `environment(forestsearch::mr_exp_forestsearch_ci)$mr_exp_calibration_parents`.
  - Lines 219–233: MR = parent coordinate − a − f, with at least two inner draws (line 214). The IJ scale is the finite-bank `mr_exp_block_ij`, and `T` is centred at `coords[id]`, the observed coefficient of the child-selected identity.
  - `mr_exp_mr_calibration.R` 164: the type-1 quantile.
  - Line 171: the simultaneous function maximises over all 2G coordinates. It was left unchanged.
  - `mr_exp_forest_identifier.R` 72: `mr_exp_forest_fit` goes through `.fs_mr_assemble`.
  - `clinical.R` 15–44: cell-centred `six_fit` (15–26), `six_selector` (27–36), `six_sim` (37–44).
  - `mr_exp_forestsearch_ci` 85–143: the forest/DINA/GRF dispatch, with forest restricted to Cox HR.
  - The private helpers listed in v03 F1/F3 exist under those names: `.fs_mr_assemble`, `.fs_mr_pieces`, `.fs_binary_cells`, `.fs_existence_reason`, `.consistency_cox_pieces`, `.dfbeta_glm`, `.fs_mr_ij_var`, `.fs_mr_se_from_ij` and `mr_exp_observed_replay_state`.
  - DESCRIPTION has no `Collate:` field.
- **G2.** After `devtools::document()`, the staged diff against `8f739e7b` is:
  - new `R/fs_mr_fixed_family.R`;
  - 7 new `man/fs_ff_*.Rd`;
  - `NAMESPACE` +8 lines, all `export(fs_ff_*)`, with no other line changed;
  - new files under `development_experimental/fixed_family_api_2026-12-07/`.

  The three `dev/tasks/` inputs also appear in the diff below because they were committed in `ddb1a494`.
- **G3.** All checks passed (table below).

```
$ git diff --cached --stat 8f739e7b        # G2, at commit time (this report added after this listing)
 NAMESPACE                                          |    8 +
 R/fs_mr_fixed_family.R                             |  550 +++++
 .../REQUIREMENTS_fs_mr_branch_2026-12-07_v03.md    |  145 ++
 .../TASK_fs_mr_fixed_family_F1-F7_2026-12-07.md    |  116 +
 dev/tasks/manuscript_2026-12-06_v15.qmd            | 2340 ++++++++++++++++++++
 .../results/c8_diff_stat.txt                       |    1 +
 .../fixed_family_api_2026-12-07/results/checks.csv |   32 +
 .../results/session.txt                            |    3 +
 .../results/smoke_ci_route.txt                     |    9 +
 .../fixed_family_api_2026-12-07/smoke_ci_route.R   |   45 +
 .../fixed_family_api_2026-12-07/verify.R           |  224 ++
 man/fs_ff_calibrate.Rd                             |   51 +
 man/fs_ff_fit.Rd                                   |   65 +
 man/fs_ff_gh.Rd                                    |   35 +
 man/fs_ff_observed.Rd                              |   45 +
 man/fs_ff_selector_max.Rd                          |   53 +
 man/fs_ff_simultaneous.Rd                          |   46 +
 man/fs_ff_unadjusted.Rd                            |   25 +
 18 files changed, 3793 insertions(+)

$ git diff --cached --stat 8f739e7b -- R/ src/ inst/        # C8
 R/fs_mr_fixed_family.R | 550 +++++++++++++++++++++++++++++++++++++++++++++++++
 1 file changed, 550 insertions(+)
```

`verify.R` runs C8 on the working tree before staging. There, tracked changes under `R/ src/ inst/` were empty and the only untracked file was `R/fs_mr_fixed_family.R` (`results/c8_diff_stat.txt`).

## Functions (all in `R/fs_mr_fixed_family.R`, prefix `fs_ff_`, all exported and documented)

| Spec | Function | Notes |
|:--|:--|:--|
| F1 | `fs_ff_fit(data, candidates, spec, include_complement = TRUE, subject_id)` | Returns the `mr_exp_forest_fit` fields (`beta_sub`, `beta_comp`, `se_sub`, `se_comp`, `Psi` n×2G, `covariance`, `labels`, `candidates`, `complement_members`, `log_scale`, `existence`, `missing_screen_fit`, `subject_id`) plus `include_complement`, with class `fs_ff_fit`. Cox uses native DFBETA and GLM uses HC3 through `.fs_mr_assemble`, with no cell-centring. Supports survival, binary, continuous and count. The count existence rule is the native IRR rule (at least one positive count per arm). With `include_complement = FALSE`, the complement columns are NA (Table 1). |
| F2(i) | `fs_ff_selector_max()` | Argmax of the finite states, first on ties, NA when none is finite. |
| F2(ii) | `fs_ff_selector_threshold(se, c_screen, c_cons, p_star)` | t_g = max{c_screen, c_cons + z_{(1+p*)/2} s_g}. Inclusive and unrounded, with s_g fixed. The largest admitted state wins, first on ties, NA when none is admitted. The thresholds are kept in `attr(, "threshold")`. Table 2 uses `c_screen = -Inf, c_cons = 0, p_star = 0.90`. |
| F3 | `fs_ff_observed(fit, select, observed_bank)` | Engine `mr_exp_observed_replay_state` (zero parent) at Ĥ = select(β̂). Returns, per target, β̂, β̃, b and its two parts, the ordinary SE, the IJ SE and its source, and the retained count. Includes the "Unadjusted" and "MR-IJ normal" rows. |
| F4 | `fs_ff_calibrate(fit, select, star, inner, observed, parallel_args = NULL)` | Calls the engine's `mr_exp_calibration_bank`, `mr_exp_mr_calibration_quantile`, `mr_exp_ordinary_quantiles` and `mr_exp_ordinary_limits` unchanged. Returns "MR-IJ calibrated" and "MR-SE calibrated" L₁/U₁/L₂/U₂ for both targets, the quantiles, and counts (first-level draws, parents with a winner, finite IJ and ordinary roots, retained inner draws). |
| F5 | `fs_ff_simultaneous(x, star, observed = NULL, selected = NULL)` | Separate subgroup and complement families. c_L, c_U and c₂ use type-1 quantiles of Z = Ψᵀξ / ‖Ψ_j‖₂. A family is unavailable if any scale is non-finite or ≤ 0. Returns "Simultaneous" rows (centre β̂) and "MR-simultaneous" rows (centre β̃), each scaled by the selected coordinate's ordinary SE. `x` can be an `fs_ff_fit` or an `mr_exp_forestsearch_ci()` result. |
| F6 | `fs_ff_unadjusted(fit, selected)` | β̂ ∓ z₀.₉₅ŝ and ± z₀.₉₇₅ŝ for both targets. Also part of the F3 output. |
| F7 | `fs_ff_gh(fit, selected, observed_bank, r = 1/12, n = nrow(fit$Psi))` | root_b = max_g{D_g,b − λ(β̂_Ĥ − β̂_g)} over the fitted subgroup coordinates, with λ = n^{r−1/2}. Returns the roots, the adjustment (mean root), the estimate β̂_Ĥ − adjustment, and the lower bound β̂_Ĥ − q₀.₉₅ (type 1). |

All estimates and bounds are on the working (log for ratio measures) scale. Banks are supplied by the caller as Gaussian multipliers with rows in data order. The engine is reached as `environment(mr_exp_forestsearch_ci)`.

## Acceptance checks

The checks ran with `Rscript development_experimental/fixed_family_api_2026-12-07/verify.R <lib>` against the package from `R CMD build --no-build-vignettes --no-manual`, installed with `R CMD INSTALL -l <tmp lib>` (not `load_all`).

Fixtures were generated with `set.seed(20261207)` under Mersenne-Twister:
- **Table 1:** n = 400, strata 20/40/80/260, 1:1 within strata, σ = 10, γ = (8, 2, 3, 1), continuous MD, family g₁ = {x₁ = 1}, g₂ = {x₂ = 1}.
- **Table 2:** `run.R` lines 8–15 with k = 0, Cox HR, the six-candidate family. The first draw selected a subgroup under F2(ii).

The banks have 200 observed, 50 first-level and 200 inner columns.

| Check | Fixture | Result | Criterion | Max abs diff |
|:--|:--|:--|:--|:--|
| C1 F1 = `mr_exp_forest_fit` (every field it returns) | Table 1 (MD), Table 2 (Cox) | pass | `identical()` | 0 |
| C1 subgroup-only: subgroup block identical, complements NA | both | pass | `identical()` | 0 |
| C2 threshold max{−∞, 0 + z_{0.95} s} = `qnorm(.95)*se` | Table 2 | pass | `identical()` | 0 |
| C2 F2(ii) = `six_selector` on 2,000 perturbed and 2,000 wide random states | Table 2 | pass | `identical()` | — |
| C2 edges: at threshold → admitted; all just below → NA; tie → first; NA state never admitted | constructed | pass | `identical()` to the expected and to `six_selector` | — |
| C2 F2(i): argmax, first on ties, NA when nothing is finite | constructed | pass | `identical()` | — |
| C3 selected index = `fs_mr_inference` (maxeff, gaussian, ij, two_term, include_complement) | both | pass | `identical()` | — |
| C3 β̃ and IJ SE, selected and complement | Table 1 / Table 2 | pass | `all.equal(tol = 1e-8)` | 4.4e-16 / 4.5e-17 |
| C3 MR-IJ normal two-sided interval, selected | Table 1 / Table 2 | pass | `all.equal(tol = 1e-8)` | 0 / 5.6e-17 |
| C4 F3 β̃ and IJ SE = engine replay in `mr_exp_forest_layers` | both | pass | `identical()` | 0 |
| C4 "MR-IJ calibrated" = engine "Nested MR calibrated IJ" | both | pass | `identical()` | 0 |
| C4 "MR-SE calibrated" = engine "Ordinary robust-SE MR" | both | pass | `identical()` | 0 |
| C4 finite-root counts = engine states | both | pass | `identical()` | 0 |
| C5 c_L, c_U, c₂ = `six_sim` on the subgroup columns and on the complement columns | Table 2 | pass | `identical()` | 0 |
| C5 subgroup family = `six_sim`; subgroup-only complement unavailable | Table 1 | pass | `identical()` | 0 |
| C5 MR-simultaneous endpoints = β̃ ∓ s c | Table 2 | pass | `identical()` | 0 |
| C6 β̂ ∓ z₀.₉₅ŝ, ± z₀.₉₇₅ŝ, both targets | Table 2 | pass | `identical()` | 0 |
| C7 λ, mean root, estimate, lower bound = direct transcription of eq. 2.6 | Table 1 | pass | `all.equal(tol = 1e-8)` | 0 |
| C7 roots | Table 1 | pass | `all.equal(tol = 1e-8)` | 0 |
| C8 only new files under `R/ src/ inst/` vs `8f739e7b` | repo | pass | name-status | — |

`results/checks.csv` has one row for each of the 31 checks.

**Why C3 uses a tolerance.** `fs_mr_inference` draws its bank internally, but it calls `set.seed(seed)` at line 615 and then draws `matrix(rnorm(n * draws), n, draws)` at line 702 with no RNG use in between. The same bank is therefore reproduced exactly from the seed, and the `run.R` 41–49 fallback was not needed. Its arithmetic path differs from the engine's (`.fs_mr_ij_var` versus the blocked IJ), so agreement is to rounding (≤ 4.4e-16), not bit-for-bit. The tolerance of 1e-8 follows CLAUDE.md.

**Extra smoke check (outside C1–C8).** `smoke_ci_route.R` covers the F5 route through `mr_exp_forestsearch_ci()` (Table 3 / D7). It ran the forest maxeffCons analysis on `survival::gbsg` with 200 observed draws, a supplied 50-column `star` and 50 inner draws, sequentially, in 14.8 s. G = 1744 and the winner was `q1.1 & q27.1`. `fs_ff_simultaneous(ans, star)` reproduced `six_sim` on the calibration fit's subgroup and complement columns exactly. Its MR centres equal the native "Original normal MR-IJ" estimates. Output: `results/smoke_ci_route.txt`.

This smoke check found a defect in the first draft. For an `mr_exp_forestsearch_ci()` result, the MR centre was read from `calibration$observed`, which exists only when an observed bank is supplied, so it came back NA. The fix reads the MR centre from the result's "Original normal MR-IJ" rows. The engine itself checks that value against the observed-bank replay (`mr_exp_native_calibration.R` 189–191). After the fix, C1–C8 were rerun on a fresh build and install.

## Deferred / for the forestsearch chat

1. **Outcome coverage of the checks.** F1 supports binary and count, but C1–C8 exercise only Cox HR and continuous MD (Tables 1–2). The count route uses the native IRR existence rule. `mr_exp_forest_fit` itself rejects count, so it has no reference to compare against.
2. **Table 3 banks.** `mr_exp_forestsearch_ci()` does not return its generated first-level bank. For F5 on that route, supply `calibration = list(star = ...)` explicitly (as the smoke check does), with rows in the result's `subject_id` order.
3. **No observed selection.** When Ĥ = ∅, F3 returns `selected_index = NA` with no rows. The ITT complement analysis (v15 line 516) is left to the analysis files.
4. **Nominal level fixed at 95%.** F3–F7 use the 0.95/0.05/0.975/0.025 levels of v15 and the engine, and the column names are `lower_95` etc.
5. **D5 consequence (manuscript, not code).** Under native DFBETA, v16 must revise v15 line 526 and S5.3 (lines 1817–1837). The `six_fit` cell-centring in `clinical.R` 15–26 is not reproduced, so Table 2 numbers will change slightly.
6. **Build side effect.** `devtools::document()` compiles `src/` in place and leaves `src/forestsearch.so` and `src/mr_exp_forest_winners.o`, which are not git-ignored. They were deleted before building and are not committed.
