# REPORT: exact forest-search replay, one-case proof of concept (v01)

| | |
|:--|:--|
| Date | Mon 7 Dec 2026 |
| Task | `dev/tasks/TASK_fs_exact_replay_poc_v01.md` (committed alone as `79e53168`) |
| Repository | forestsearch, `experimental/mr-development`, base HEAD `d7273caf1919b30e93382af7d2cb328264a5a422` |
| Library | `~/R/fs-mr-dev/d7273caf1919`; `RemoteSha` = the base HEAD. Loaded from that library in every step (asserted in the script) |
| Script | `development_experimental/exact_replay_poc_2026-12-07/exact_replay_poc.R` (`Rscript … <case> <step>`) |
| Outputs | `case1/`, `case2/`, `case2b/` (CSV); intermediate `.rds` objects were kept in the session scratch directory and are not committed |
| Changed | Nothing under `R/`, `src/`, `inst/`, `man/`; no existing file; installed library and fs-post-selection untouched (the h15 pool file was only read) |

## Outcome

| Case | G0 | G-data | A | A2 | B | C | Stopped? |
|:--|:--|:--|:--|:--|:--|:--|:--|
| 1 (GBSG) | PASS | n/a | PASS | PASS | PASS | PASS | No |
| 2 (h15, trial 20941) | PASS | PASS | PASS | PASS | PASS | PASS | No |
| 2b (Case 2, `hr.threshold` 0.90, `hr.consistency` 0.80; Steps 2–3) | PASS | n/a | PASS | PASS | PASS | PASS | No |

Every gate passed on the first gated run, so the task ran to completion. No rule, family or tolerance was changed.
- During development, three bugs in my own script stopped the run before any gate was evaluated. None of them touched a gate's definition:
  - wrong column names for `df.est`;
  - a frame sanity check that ignored the native two-level cut encoding (`qk.0`/`qk.1`);
  - `pmax()` dropping matrix dimensions.

  After each fix the step was re-run from the start.
- Gate C applied the native `sort_subgroups()` to **all 5,000 draws**, not only 200. The vectorised equivalent was also checked against it on all 5,000.

G0 evidence:
- `pwd` and toplevel were both `/home/larryleon/Documents/GitHub/forestsearch`.
- The branch was `experimental/mr-development` at `d7273caf…`, and `git status --porcelain --untracked-files=no` was empty.
- `RemoteSha` matched.

## Case 1: GBSG data analysis

### Step 1: current behaviour (installed `mr_exp_forestsearch_ci()`)

| Item | Value |
|:--|:--|
| Selected rule | `{er <= 0} & {size <= 35}` (as in the manuscript) |
| Size; events control / treated | 61; 19 / 15 |
| log HR (HR) | 0.9309 (2.537) |
| Native MR family size | 1,744 |
| Calibration | ran |

The current-route intervals are in `case1/step1_intervals.csv` and in the comparison table below. They include `fs_ff_simultaneous(result, star)`.

### Diagnosis table (the Section 9B family by native status)

| Native status | Section 9B candidates |
|:--|--:|
| 0 variance | 0 |
| 1 prevalence | 0 |
| 2 redundancy (`rmin`) | 124 |
| 3 event minima (`d0.min`, `d1.min`) | 206 |
| 4 size (n = `n.min`) | 4 |
| 5 fit | 0 |
| 6 effect (`hr <= hr.threshold`) | 1,289 |
| 7 passed | 121 |
| **Total** | **1,744**, equal to the Step 1 native MR family (1,744) |

- 334 of the 1,744 candidates in the current MR family were excluded by the native search before any effect was looked at: redundancy 124, event minima 206, size 4.
- The eligible family E (statuses 0–5 passed) has 1,410 candidates.

### Gate evidence

| Gate | Evidence |
|:--|:--|
| Inputs | Captured `yy`, `dd` and `tt` are identical to `df.est`'s outcome, event and treatment, in the same row order. `df.est` IDs are in input order. `zz` (686 × 66) equals the two-level encoding of `df.est`'s q1–q33. `use_lasso`, `use_grf` and `use_dina` are all FALSE as recorded. The selected membership from `forestsearch(mr_inference = FALSE)` equals Step 1's |
| A tallies | Replay = native for all eight: 2211 / 2069 / 2069 / 1943 / 1454 / 1410 / 1410 / 121 |
| A survivors | 121 = 121, the same `grp` set. `n`, `E` and `d1` are identical. Largest relative HR difference is 0 |
| A2 | G = 1,410; max \|β − log HR\| = 1.1e-16 |
| B | 9 admitted distinct memberships, equal to the 9 native passers (none extra on either side). For all 9, the literal rounded Pcons equals the native Pcons exactly. The literal winner is `{er <= 0} & {size <= 35}` (kk 183), the native winner's membership (n = 61). `select()` returns the same index (128). The literal and threshold admission sets agree on all 1,410 candidates |
| C | 0 disagreements in 5,000 draws, both literal vs `select()` and vectorised vs `sort_subgroups()`. 4,941 draws have a winner (59 none); 3,432 have a winner other than the observed one |

### Comparison (HR scale, estimate and two-sided 95% interval)

| Target | Procedure | Current route (Step 1) | Exact route (family E) |
|:--|:--|:--|:--|
| Selected | Unadjusted | 2.537 (1.245, 5.168) | 2.537 (1.245, 5.168) |
| Selected | Simultaneous | 2.537 (0.642, 10.022) | 2.537 (0.658, 9.784) |
| Selected | MR-simultaneous | 1.490 (0.377, 5.885) | 1.622 (0.420, 6.255) |
| Selected | MR-IJ normal | 1.490 (0.654, 3.393) | 1.622 (0.686, 3.834) |
| Selected | MR-IJ calibrated | 1.490 (0.754, 3.312) | 1.622 (0.819, 3.347) |
| Selected | MR-SE calibrated | 1.490 (0.678, 3.174) | 1.622 (0.739, 3.043) |
| Complement | Unadjusted | 0.608 (0.469, 0.789) | 0.608 (0.469, 0.789) |
| Complement | Simultaneous | 0.608 (0.386, 0.958) | 0.608 (0.386, 0.958) |
| Complement | MR-simultaneous | 0.638 (0.405, 1.006) | 0.636 (0.403, 1.002) |
| Complement | MR-IJ normal | 0.638 (0.389, 1.049) | 0.636 (0.386, 1.047) |
| Complement | MR-IJ calibrated | 0.638 (0.486, 0.838) | 0.636 (0.484, 0.830) |
| Complement | MR-SE calibrated | 0.638 (0.493, 0.824) | 0.636 (0.492, 0.818) |

Exact route details:
- **Observed:** 4,941 of 5,000 draws retained for each target, with IJ source `ij` for both.
  - Selected: bias 0.4475 (selection 0.4441, fixed 0.0034); IJ SE 0.4390 against an ordinary SE of 0.3630.
  - Complement: bias −0.0445; IJ SE 0.2545 against an ordinary SE of 0.1328.
- **Calibration:** 987 of 1,000 parents have a winner; 987 usable IJ roots and 987 usable SE roots per target; 491,592 retained inner draws.
- **Timings (s):**
  - `select` 0.00, `fs_ff_observed` 8.1, `fs_ff_calibrate` 16.9, `fs_ff_simultaneous` 1.5, `fs_ff_unadjusted` 0.00;
  - `fs_ff_fit(E)` 10.2; Step 1 31.2; native search 1.9; evaluating all 2,211 combinations 5.4.

### Step 5: the current family on the same footing

- **At zero perturbation:** the threshold selector on the 1,744-candidate Section 9B family picks `{er <= 0} & {size <= 35}`. That is kk 183, n = 61, 19 / 15 events, HR 2.537, native status 7. It is the native winner, so Case 1 shows no zero-perturbation failure.
- **Over the 5,000 observed draws:** 4,947 draws have a winner.
  - **14.8%** of all draws (14.9% of draws with a winner) pick a candidate outside E.
  - Winners by native status: redundancy 152, event minima 578, size 8, effect 68, passed 4,141.

## Case 2: simulated trial h15, ID 20941

The DGM was read (read-only) from the h15 pool file.

### Step 1

| Item | Value |
|:--|:--|
| Selected rule | `{er <= 8} & !{meno}` |
| Size; events control / treated | 65; 18 / 27 |
| log HR (HR) | 0.5883 (1.801) |
| Native MR family size | 1,587 |
| Calibration | **did not run**: "Zero-perturbation forest reselection differs from the native selected index." (as expected) |

**Gate G-data: PASS.** The rule, size and events by arm match the pilot.

### Diagnosis table

| Native status | Section 9B candidates |
|:--|--:|
| 0 variance / 1 prevalence | 0 / 0 |
| 2 redundancy | 131 |
| 3 event minima | 11 |
| 4 size (n = `n.min`) | 10 |
| 5 fit | 0 |
| 6 effect | 1,383 |
| 7 passed | 52 |
| **Total** | **1,587**, equal to the Step 1 native MR family (1,587) |

E has 1,435 candidates.

### Gate evidence

| Gate | Evidence |
|:--|:--|
| Inputs | As in Case 1: all identity checks hold, and the selected membership equals Step 1's |
| A tallies | Replay = native: 2211 / 2068 / 2068 / 1927 / 1609 / 1435 / 1435 / 52 |
| A survivors | 52 = 52, same set, identical `n` / `E` / `d1`, HR relative difference 0 |
| A2 | G = 1,435; max \|β − log HR\| = 1.1e-16 |
| B | One admitted membership, equal to the single native passer, with rounded Pcons 0.95 on both. Literal winner `{er <= 8} & !{meno}` (kk 555) = native winner; `select()` gives the same index (313) |
| C | 0 disagreements in 5,000 draws. 4,450 have a winner (550 none); 2,714 have a winner other than the observed one |

### Comparison (HR scale)

| Target | Procedure | Current route (Step 1) | Exact route (family E) |
|:--|:--|:--|:--|
| Selected | Unadjusted | 1.801 (1.010, 3.212) | 1.801 (1.010, 3.212) |
| Selected | Simultaneous | unavailable: calibration did not run, so there is no calibration fit for `fs_ff_simultaneous` | 1.801 (0.590, 5.496) |
| Selected | MR-simultaneous | unavailable: as above | 1.039 (0.341, 3.172) |
| Selected | MR-IJ normal | 1.046 (0.559, 1.957) | 1.039 (0.617, 1.752) |
| Selected | MR-IJ calibrated | unavailable: zero-perturbation reselection differs | 1.039 (0.687, 1.720) |
| Selected | MR-SE calibrated | unavailable: zero-perturbation reselection differs | 1.039 (0.569, 1.893) |
| Complement | Unadjusted | 0.601 (0.463, 0.779) | 0.601 (0.463, 0.779) |
| Complement | Simultaneous | unavailable: as above | 0.601 (0.379, 0.952) |
| Complement | MR-simultaneous | unavailable: as above | 0.629 (0.397, 0.996) |
| Complement | MR-IJ normal | 0.628 (0.394, 1.002) | 0.629 (0.397, 0.995) |
| Complement | MR-IJ calibrated | unavailable: zero-perturbation reselection differs | 0.629 (0.498, 0.822) |
| Complement | MR-SE calibrated | unavailable: zero-perturbation reselection differs | 0.629 (0.490, 0.833) |

Exact route details:
- **Observed:** 4,450 draws retained per target, IJ source `ij`.
  - Selected: bias 0.5497 (selection 0.5077, fixed 0.0420); IJ SE 0.2665 against an ordinary SE of 0.2951.
  - Complement: bias −0.0457; IJ SE 0.2341 against an ordinary SE of 0.1327.
- **Calibration:** 911 of 1,000 parents have a winner; 911 usable IJ and SE roots per target; 448,352 retained inner draws.
- **Timings (s):**
  - `fs_ff_observed` 6.1, `fs_ff_calibrate` 16.0, `fs_ff_simultaneous` 1.2;
  - `fs_ff_fit(E)` 9.4; Step 1 17.7; native search 1.4; evaluating all combinations 5.1.

### Step 5: the current family on the same footing

- **At zero perturbation:** the current family's threshold selector picks `{pgr <= 8} & !{meno}` (kk 1428), n = **60**, 15 / 28 events, HR 1.833.
  - Its native status is **4, size**: the native search excludes `nx <= n.min`, so n = 60 = `n.min` is out. The Section 9B family admits it with `length(mem) >= n.min`.
  - It has a larger HR than the native winner (1.801) and passes the consistency floor, so the current replay selects it. This is the cause of the pilot's zero-perturbation stop for this trial.
- **Over the 5,000 observed draws:** 4,601 have a winner.
  - **46.3%** of all draws (50.3% of draws with a winner) pick a candidate outside E.
  - Winners by native status: redundancy 9, event minima 928, size 1,377, effect 268, passed 2,019.

## Case 2b: `hr.threshold = 0.90`, `hr.consistency = 0.80` (Steps 2–3)

| Gate | Evidence |
|:--|:--|
| A | Tallies equal: 2211 / 2068 / 2068 / 1927 / 1609 / 1435 / 1435 / 139. 139 = 139 survivors, identical `n` / `E` / `d1`, HR difference 0 |
| A2 | G = 1,435; max \|β − log HR\| = 1.1e-16 |
| B | 4 admitted distinct memberships = 4 native passers, none extra on either side. Winner `{er <= 8} & !{meno}` (kk 555) = native winner; `select()` agrees (index 313) |
| C | 0 disagreements in 5,000 draws. 4,975 have a winner (25 none); 3,179 have a winner other than the observed one |

- The diagnosis table is the same as Case 2's, except that 1,296 candidates have status 6 and 139 have status 7 (`case2b/step2_diagnosis.csv`).
- Timings (s): native search 1.9, all combinations 5.1, `fs_ff_fit(E)` 9.2, Gate C with native `sort_subgroups()` on 5,000 draws 2.3.

## Coverage of the native algorithm

| Native step | How the replay covers it | Shown by |
|:--|:--|:--|
| Enumeration | The native `combo_info`, `get_covs_in()` and `L`, captured from the native call to `search_combinations_parallel()`. The family is listed in enumeration order (kk) | A (`n_evaluated`) |
| Variance (0) | Native `evaluate_combination_with_status()` with captured inputs. It depends only on Z, so it is fixed under perturbation | A |
| Prevalence (1), `minp` = 0.025 | As above | A |
| Redundancy (2), `rmin` = 5 | As above | A |
| Event minima (3), `d0.min` = `d1.min` = 10 | As above. It depends only on observed events and memberships | A |
| Size (4), `nx <= n.min` excluded | As above | A |
| Fit (5), existence check, Cox fit, survfit | As above. Fit failure is a property of the observed data, so the family is fixed at what the search could fit | A; A2 (the clinical fit reproduces the search's log HR to 1e-16) |
| Effect screen, `hr > hr.threshold` | Applied per draw: `exp(b) > hr.threshold`. `select()` uses the inclusive `b >= log(hr.threshold)`, which differs only on a null set | A (at the observed value), B, C |
| `m1.threshold` | **Not reproduced.** Inert here (`m1.threshold = Inf`, recorded). If it were finite it would be a fixed, data-only filter on treated-arm median survival, with no perturbation dependence, but this prototype does not apply it | recorded args |
| Near-duplicate removal (`remove_near_duplicate_subgroups`) | **Not reproduced as a step.** The native removal drops rows whose K, n, E, d1, m1, m0, HR and limits all agree after rounding to 0.001. In practice these are same-K duplicates of one membership. The replay keeps such duplicates; they carry identical coefficients, and gates compare memberships. A distinct-membership pair that matches on all of those rounded statistics would be removed natively and kept by the replay. That did not occur here: Gate B admitted sets are equal | B |
| Preview sort and truncation (`max_subgroups_search`) | The sort only orders candidates; ties fall to K, then enumeration order, which the replay keeps. Truncation is inert (`max_subgroups_search = Inf`) and **not reproduced** for finite values | B, C |
| Consistency: method, rounding, cutoff | Resample closed form `round(max(0, 2Φ((b − log hr.consistency)/se) − 1), digits) >= pconsistency.threshold`, with se held at the observed value. Rounded Pcons equals the native value for every native passer | B (exact Pcons agreement), C (literal = threshold form) |
| `stop_threshold` | Inert (NULL, recorded) and **not reproduced** for non-NULL values. For `maxeffCons`, first-passer stopping returns the sort winner by construction, so it would not change the pick | recorded args |
| Final sort and pick | Native `sort_subgroups(…, "maxeffCons")` (`setorder(-hr, K)`, stable) on the admitted candidates at every one of 5,000 draws. `select()` and the vectorised form agree exactly | B, C |

Other native details not reproduced, both inert or absent here:
- `N.x < 10` returns NULL in consistency; this is inert because `n.min` = 60.
- When the closed form returns NA, the native code falls back to literal splitting. It did not occur: all closed forms were finite.

`use_twostage` is recorded as TRUE (the default). Under `consistency_method = "resample"` the two-stage path short-circuits to the closed form (`R/subgroup_consistency_helpers.R`, comment at line 1868, code 1874 onward). The exact Pcons agreement in Gate B confirms this.

## The four source statements

1. **Confirmed, with one small correction.**
   - The Section 9B family is built at `R/forestsearch_main.R` 3919–3939. The enumeration code itself runs 3925–3939, with the gap comment at 3919–3923. The same lines are in tag `v0.5.0`.
   - The family is every ≤ `maxk` combination with `length(mem) >= n.min`.
   - The diagnosis tables show the code comment under-states the gaps. It names the event minima and `max_subgroups_search`, but the family also skips:
     - redundancy (`rmin`): 124 and 131 candidates;
     - variance and prevalence: none excluded in these cases;
     - the strict size rule: 4 and 10 candidates at n = `n.min`.
2. **Confirmed.**
   - `evaluate_combination_with_status()` is at `R/subgroup_search.R` 598–760.
   - The status order is 0 variance, 1 prevalence, 2 redundancy, 3 event minima, 4 `nx <= n.min`, 5 fit, 6 `hr <= hr.threshold`.
   - Status 5 also covers the existence check and a survfit failure.
3. **Confirmed.**
   - The capture is at `inst/mr-exp/mr_exp_native_reference.R` 21–28 (the `.fs_mr_assemble` rebinding; the task's 20–27 is off by one) and 86–96 (frame fields).
   - The selector is at `inst/mr-exp/mr_exp_forest_consistency.R` 3–23 (floors `pmax(effect_floor, c_cons + z·se)`).
   - The check is at `R/mr_exp_forestsearch_ci.R` 169–170.
   - Case 2, Step 5 shows the consequence concretely: the current selector picks `{pgr <= 8} & !{meno}`, n = 60. The native search excluded it at status 4.
4. **Confirmed.**
   - Rounding is at `R/subgroup_consistency_helpers.R` 1499, the cutoff at 1549, the closed form at `R/consistency_resample.R` 456, and the two-stage bypass at 1868 onward.
   - The sort is at `sort_subgroups()` 586–588 (`setorder(-hr, K)`).
   - The MR threshold form is at `R/fs_mr_inference.R` 676–677, with the first-largest pick at 170.
   - The two forms agreed on every one of the 15,000 draws in Cases 1, 2 and 2b.
   - One nuance: the native consistency stage computes `sigma_D` from its own Cox fit, with a warm start. The replay uses `fs_ff_fit()`'s scale. They agreed exactly after rounding on all native passers.

## Plain-language reading

The design works on these cases. The replay family is the set of candidates the native search itself found eligible, collected with the search's own code and inputs:
- It reproduces the native filter tallies and effect-screen survivors exactly.
- It reproduces the native passers and winner at zero perturbation.
- The literal native rule, ranked by the native `sort_subgroups()`, and the fast threshold selector pick the same winner at all 15,000 perturbed states.

In Case 2, the configuration that stopped the pilot, the exact route runs end to end and gives all six procedures for both targets. The pilot's failure came from the current family admitting a 60-subject subgroup that the search's own `n > n.min` rule had excluded.

What changed in the intervals:
- **Case 1.** The selected subgroup's MR centre moves from 1.49 to 1.62.
  - The current family is 24% larger (1,744 vs 1,410), and 14.8% of its perturbed winners fall outside E. Both inflate the estimated selection bias.
  - The MR intervals shift up accordingly; for example, MR-IJ calibrated goes from (0.75, 3.31) to (0.82, 3.35).
  - Simultaneous bounds narrow slightly because the family is smaller.
  - Complement results are essentially unchanged.
- **Case 2.** The current route provides only the unadjusted and normal MR-IJ rows. The exact route adds Simultaneous, MR-simultaneous and both calibrated intervals. Selected: MR estimate 1.04, MR-IJ calibrated (0.69, 1.72), MR-SE calibrated (0.57, 1.89).
  - Its normal MR-IJ centre (1.039) is close to the current native one (1.046), but its interval is narrower: (0.62, 1.75) vs (0.56, 1.96).
  - Under the current family, about half the perturbed winners are candidates the search could never select.

## Notes

- **Verification.** It consists of the task's own gates, implemented in the script. No `tests/testthat/` file was added, because the task restricts changes to the new folder. Neither the full test suite nor any R CMD check was run.
- **Not committed.** The `.rds` intermediates, including the bank matrices and the Step 1 result, stay in the session scratch directory. The pool file was not copied.
