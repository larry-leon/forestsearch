# forestsearch development requirements: `experimental/mr-development` (v03)

| | |
|:--|:--|
| Date | Mon 7 Dec 2026 |
| For | The dedicated forestsearch chat (Stage 2). Claude Code does the repository work; Larry pushes |
| Scope | **forestsearch functionality only**: what must exist on the branch so that every rev2 analysis can run through exported forestsearch functions. Simulation designs, compute and manuscript labels are Stage 3 and are kept in v01 (`REQUIREMENTS_fs_mr_branch_2026-12-07.md`) |
| Branch read | `experimental/mr-development` at `8f739e7b342f3b23c6f15373c48332f03281b5e5` (read-only) |
| Definitions | Manuscript v15 (`manuscript_2026-12-06_v15.qmd`); line numbers refer to it |
| Decisions | D1–D7 **agreed by Larry, 7 Dec 2026 02:38** (§5) |
| Status | A specification. It is not a task document and authorizes no repository work by itself |

**Changes from v02:** decisions D1–D7 recorded. F1c (cell-centring), F8 (event-mask wrapper) and the bundled entry point are dropped. The function list is F1–F7.

---

## 1. Rules (binding)

1. **forestsearch is self-sufficient.** Its Cox and GLM routes are the analysis routes. Missing machinery is added to the branch in sound working form.
2. **Never modify an existing forestsearch function.** Anything new is an independent function and may call existing functions unchanged. If `f(A,B)` needs a changed `A`, add `A_new` and `f_new(A_new,B)`. This covers `fs_mr_inference`, `mr_exp_forestsearch_ci`, and every private engine function in `inst/mr-exp/`.
3. **`fs_mr_inference()` stays as it is.** It is the existing independent function for observed MR.
4. **Robust variance.** GLM/linear uses HC3 (`.dfbeta_glm`). Cox uses native DFBETA in every scenario (D5).
5. **Everything the analyses call must be exported** and documented. Stage 3 calls no `:::` functions.
6. **Gaussian multipliers** throughout (D3).

---

## 2. What already exists (verified at `8f739e7b`)

| Piece | Status | Fits v15? |
|:--|:--|:--|
| `fs_mr_inference()` | Exported | Observed MR, two-term IJ, finite-bank IJ rule, target-specific retained sets: **yes**. Its consistency screen rounds through `.fs_pcons_eff` (lines 671–677), which is not the unrounded rule (D6). Returns no one-sided unadjusted bound |
| `mr_exp_forestsearch_ci()` | Exported (`local()` closure) | Calibrated IJ and calibrated ordinary bounds after `forestsearch()` for DINA, GRF, and forest maxeffCons on Cox HR (lines 85–143). No prespecified family. **No simultaneous rows** |
| `mr_exp_calibration_bank()`, `mr_exp_calibration_parents()`, `mr_exp_block_ij()` | Private (`inst/mr-exp/mr_exp_blocked_calibration.R`) | Two-level calibration engine: **yes** (numerator D*_{Ĥ*} − b* centred at observed β̂, lines 219–233; ≥ 2 inner draws; finite-bank IJ). Takes any selector returning one index or NA per column |
| `mr_exp_ordinary_roots/quantiles/limits()` | Private (same file) | MR-SE calibrated: **yes** |
| `mr_exp_mr_calibration_quantile()` | Private (`mr_exp_mr_calibration.R:164`) | Type-1 quantile: **yes** |
| `mr_exp_mr_calibration_simultaneous()` | Private (`mr_exp_mr_calibration.R:171`) | **No.** Takes the maximum over all 2G coordinates; v15 and D2 use separate families. Leave it unchanged |
| `mr_exp_forest_fit()` | Private (`mr_exp_forest_identifier.R:72`) | Prespecified membership list → β̂, ŝ, Ψ (n×2G) through `.fs_mr_assemble`: **yes** |
| `six_selector()`, `six_sim()` | Development only (`cox_six_screened_2026-12-03/clinical.R`) | Working definitions of the inclusive fixed-threshold selector and the per-family simultaneous critical values (reference for the acceptance checks) |

The private engine is reachable unchanged as `environment(forestsearch::mr_exp_forestsearch_ci)$<name>`. The package already reaches it this way (`mr_exp_blocked_calibration.R` line 145).

---

## 3. Functions to build (F1–F7, each class b: new and independent)

Function names are placeholders; naming is the forestsearch chat's call. Every function is exported and documented.

### F1. Prespecified-family fitter

| | |
|:--|:--|
| Purpose | Fit a fixed family of named candidate subgroups and their induced complements through forestsearch's Cox or GLM route |
| Input | Data; named list of member-index vectors; `spec` (survival/HR, binary, continuous/MD, count); `include_complement` |
| Output | `beta_sub`, `beta_comp`, `se_sub`, `se_comp`, subject-aligned Ψ (n×2G, zero outside each fit), log-scale flag, existence reasons |
| Influence | Native: Cox DFBETA (`.consistency_cox_pieces`); GLM HC3 one-step (`.dfbeta_glm`). No design-cell centring (D5) |
| Definition | v15 503–526 (eqs 4.1–4.2); HC3 for OLS (299) |
| Reuses | `.fs_mr_assemble`, `.fs_mr_pieces`, `.fs_binary_cells`, `.fs_existence_reason`; model on private `mr_exp_forest_fit` |
| Accept | Identical output to `mr_exp_forest_fit` on the same inputs. Subgroup-only families allowed (Table 1) |

### F2. Fixed-family selection maps

| | |
|:--|:--|
| Purpose | Selection maps for a fixed family, applied column-wise to a G × draws matrix of coefficient states; NA when nothing is selected |
| Maps | (i) Unscreened maximal effect, first index on ties (v15 117, 160). (ii) Fixed-threshold screen: admit b_g ≥ t_g, t_g = max{c_screen, c_cons + z_{(1+p*)/2}ŝ_g}. **Inclusive and unrounded** (D6). ŝ_g held at fitted values. Largest admitted (v15 352–356, 539, 1842) |
| Accept | Map (ii) matches `six_selector` (`clinical.R` 27–36). Edge tests: exactly at threshold → admitted; none admitted → NA; ties → first |

### F3. Observed MR and MR-IJ normal from a supplied fit and selector

| | |
|:--|:--|
| Purpose | Observed two-term adjustment b, β̃, finite-bank IJ scale and MR-IJ normal bounds for both targets, from the F1 fit and an F2 selector, using a supplied observed bank |
| Definition | v15 365–376, 541–548, 1866–1908 (target-specific retained sets; one draw suffices for the means; corrected → raw → ordinary IJ) |
| Reuses | `.fs_mr_ij_var`, `.fs_mr_se_from_ij`; model on private `mr_exp_observed_replay_state` |
| Accept | With map (i) and the same Gaussian bank, agrees with `fs_mr_inference(reselection="maxeff", multiplier="gaussian", ci_method="ij", ij_residual="two_term", include_complement=TRUE)`. The Table 2 test block (`cox_six_screened` `run.R` 41–49) is a model for the check |
| Why it is needed | `fs_mr_inference` rounds the screen threshold (D6) and draws its bank internally |

### F4. Two-level calibration for a fixed family

| | |
|:--|:--|
| Purpose | MR-IJ calibrated and MR-SE calibrated bounds: one-sided L₁/U₁ and two-sided L₂/U₂, both targets, from the F1 fit, the F2 selector, the observed β̃ and s from F3, and supplied first-level and shared inner banks |
| Definition | v15 550–581 (eqs 4.5–4.7), 1132, 1897–1908 |
| Reuses | Private `mr_exp_calibration_bank`, `mr_exp_ordinary_quantiles`, `mr_exp_ordinary_limits`, `mr_exp_mr_calibration_quantile`, unchanged |
| Accept | Identical to the private engine's "Nested MR calibrated IJ" and "Ordinary robust-SE MR" rows for the same fit, selector and banks. Returns usable-root and usable-draw counts |

### F5. Per-family simultaneous and MR-simultaneous

| | |
|:--|:--|
| Purpose | Critical values c_L = q₀.₉₅(max_j Z), c_U = −q₀.₀₅(min_j Z), c₂ = q₀.₉₅(max_j\|Z\|), with Z = first-level increment ÷ fitted ordinary SE. Computed **separately** over the subgroup columns (for the subgroup) and the complement columns (for the complement) (D2). Bounds: centre β̂ (Simultaneous) or β̃ (MR-simultaneous), scale = selected coordinate's ordinary SE. Unavailable if any scale in the family is non-finite or non-positive. Type-1 quantiles |
| Definition | v15 299, 1119–1120, 1132, 1910–1927 |
| Input | Ψ and estimates from the F1 fit **or** from a `mr_exp_forestsearch_ci()` result (its calibration fit), plus the first-level bank. Table 3 needs the second input because the installed interface returns no simultaneous rows (D7) |
| Accept | Matches `six_sim` (`clinical.R` 37–44) on the same columns and bank |
| Must not | Change `mr_exp_mr_calibration_simultaneous` |

### F6. Unadjusted bounds

| | |
|:--|:--|
| Purpose | β̂ ∓ z₀.₉₅·s_ord (one-sided) and ± z₀.₉₇₅·s_ord (two-sided), both targets, returned explicitly. May be part of the F3–F5 output rather than a separate function |
| Definition | v15 299; Tables S5–S9 |

### F7. GH root, eq. 2.6 (D1)

| | |
|:--|:--|
| Purpose | root_b = max_g{D_g,b − λ(β̂_Ĥ − β̂_g)} over the supplied observed bank, λ = n^{r−1/2}, r = 1/12 by default. Return the adjustment (mean root) and the lower bound β̂_Ĥ − q₀.₉₅(root), type 1 |
| Definition | v15 170–183, 285, 299 |

---

## 4. Coverage by table

| Table | Uses |
|:--|:--|
| 1 / S1 | F1, F2(i), F3, F4, F5, F6, F7 |
| 2 / S5 / S6 | F1, F2(ii), F3, F4, F5, F6 |
| S3 replacement (if adopted in Stage 3) | F1, F2(ii), F3, F5, F6 (F4 optional) |
| 3 / S7–S9 | Exported `mr_exp_forestsearch_ci()` (D7), plus F5 |
| 4 | Exported `mr_exp_forestsearch_ci()`; nothing new |
| S10 | Exported `mr_exp_forestsearch_ci()`; nothing new |

---

## 5. Decisions (agreed by Larry, 7 Dec 2026 02:38)

| # | Decision | Agreed | Consequence |
|:--|:--|:--|:--|
| D1 | GH | v15 eq. 2.6 | Build F7 |
| D2 | Simultaneous | Separate subgroup and complement families | Build F5 |
| D3 | Multipliers | Gaussian | All functions assume Gaussian banks |
| D4 | Delivery form | Separate exported functions; no bundled `_new` entry point | F1–F7 are composed in the Stage 3 analysis files |
| D5 | Cox influences, fixed-allocation design | Native DFBETA | No cell-centring function. v16 must revise v15 line 526 and S5.3 (1817–1837). Table 2 numbers will change slightly |
| D6 | Fixed-threshold screen | Unrounded and inclusive (v15 1842) | F2(ii) as specified |
| D7 | S4 route | Installed `mr_exp_forestsearch_ci()` (native size-qualified MR family, as in Table 4) | No event-mask wrapper. v16 states the event-gate convention for S4 as it already does for Table 4 (v15 663) |

**Deferred to Stage 3:** simulation designs, the neutral S4 cut plan, the Table S3 disposition, re-run scope, compute go/no-go, and manuscript labels. All of these are in v01.

---

## 6. Sources

Every statement above was read from the branch at `8f739e7b` or from v15 at the cited lines in the Stage 1 chat. v01 lists the files read. Nothing was run, and no repository was changed.
