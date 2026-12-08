# TASK: exact forest-search replay, one-case proof of concept (v01)

| | |
|:--|:--|
| Date | Mon 7 Dec 2026 |
| **Session must start in** | **`/home/larryleon/Documents/GitHub/forestsearch`** |
| Repository | forestsearch, branch `experimental/mr-development`, HEAD `d7273caf1919b30e93382af7d2cb328264a5a422` |
| Library | `~/R/fs-mr-dev/d7273caf1919`, the installed build of that commit |
| Authorized by | Larry, 7 Dec 2026 20:54: play out a small example on one case before any larger task; if the first case does not work, stop |
| Touches `R/`, `src/`, `inst/`, `man/` | **No.** One prototype script, its outputs and a report |
| Compute | One R process, no workers. Expected: a few minutes per case |

## Input

`~/Downloads/TASK_fs_exact_replay_poc_v01.md` (this file).

## Why

In the GBSG pilot, 7 of 45 identified trials stopped with "Zero-perturbation forest reselection differs from the native selected index." Larry's requirement: the MR replay must follow the native search's algorithm entirely, with no shortcuts.

A reading of the source at `d7273caf` gives the four statements below. **Confirm each while you work. If one is wrong, say so in the report.**

1. **The MR family skips native criteria.** `forestsearch()` builds the MR candidate family in Section 9B (`R/forestsearch_main.R`, lines 3919–3939; the same code is in tag `v0.5.0`). The family is every combination of at most `maxk` cut columns with `length(mem) >= n.min`. The code comment records two known gaps: the event minima and `max_subgroups_search` are not replayed.
2. **The native search applies more checks.** `evaluate_combination_with_status()` (`R/subgroup_search.R`, lines 598–760) applies these to each candidate, in order:
   - status 0: positive variance;
   - status 1: prevalence, `colMeans(x) >= minp`;
   - status 2: redundancy, `rmin`;
   - status 3: event minima, `d0.min` and `d1.min`;
   - status 4: size, where `nx <= n.min` is excluded, so n must exceed `n.min`;
   - status 5: Cox fit;
   - status 6: effect, where `hr <= hr.threshold` is excluded.
   
   The Section 9B family applies none of statuses 0–3, and its size rule admits n = `n.min`.
3. **The experimental function inherits that family.** `mr_exp_forestsearch_ci()` captures the family from the native call (`inst/mr-exp/mr_exp_native_reference.R`, lines 20–27 and 86–96) and builds its selector on it (`inst/mr-exp/mr_exp_forest_consistency.R`). Its zero-perturbation check (`R/mr_exp_forestsearch_ci.R`, line 170) can therefore pick a candidate the search never considered.
4. **The per-draw rule itself matches the native rule.**
   - Native consistency under `"resample"` is the closed form `round(max(0, 2 * pnorm((beta - log(hr.consistency)) / sigma_D) - 1), pconsistency.digits) >= pconsistency.threshold` (`R/subgroup_consistency_helpers.R`, lines 1499 and 1549; `R/consistency_resample.R`, line 456). The two-stage path is bypassed (line 1868).
   - The native winner is the first row of `setorder(-hr, K)` among the candidates that pass (`sort_subgroups()`, line 586).
   - The MR code uses the same rule in threshold form: admit `b >= pmax(effect_floor, c_cons + z * sigma_D)`, with z from the rounded cutoff, and take the largest (`R/fs_mr_inference.R`, lines 676–677 and 170).

## The design under test

1. **Native search:** unchanged.
2. **Replay family:** the candidates the native search's own evaluation code finds eligible, that is, statuses 0–5 passed, with the effect floor disabled.
   - Those checks depend only on memberships and observed events. A multiplier perturbation changes neither, so holding the family fixed is exact.
   - Under these settings the cut columns come from covariates only (`use_lasso`, `use_grf` and `use_dina` are all FALSE), so they do not change either. Confirm this from the native run's recorded arguments.
3. **Replay rule at each perturbation:** the native rule on the perturbed coefficients, with the observed standard errors:
   - effect above `hr.threshold`;
   - rounded closed-form consistency at or above `pconsistency.threshold`;
   - largest effect;
   - ties to fewer conditions, then enumeration order.
4. **MR machinery:** the existing fixed-family functions (`fs_ff_fit`, `fs_ff_selector_threshold`, `fs_ff_observed`, `fs_ff_calibrate`, `fs_ff_simultaneous`, `fs_ff_unadjusted`) on that family with that rule.

## Rules

1. **Prototype only.** Write new files under `development_experimental/exact_replay_poc_2026-12-07/`. Change nothing in `R/`, `src/`, `inst/` or `man/`, and no existing file.
2. **Use the native search's own inputs and functions; do not rebuild them.**
   - Capture the arguments of the native search's call to `search_combinations_parallel()` (for example with `trace()`, or with the rebinding technique in `mr_exp_native_reference.R`).
   - Evaluate candidates with the native `get_covs_in()`, `evaluate_combination_with_status()` and `get_subgroup_membership()`, called as `search_combinations_parallel()` calls them (`R/subgroup_search.R`, lines 287–307).
   - Internal functions may be called here (`:::`, `getFromNamespace`). This is package development, not a simulation analysis.
3. **Gates are stop-on-failure.** If a gate fails, report exactly what disagreed (candidates, draws, values) and stop. **Do not adjust the rule, the family or a tolerance to make a gate pass.**
4. **Case 1 is the stoppage point.** Case 2 runs only if Case 1 passes every gate. Case 2b runs only if Case 2 passes.
5. Commit locally; **never push**. Save the report in the folder **and copy it to `~/Downloads`**.

## Phase 0: setup

1. Confirm that `pwd` and `git rev-parse --show-toplevel` are both `/home/larryleon/Documents/GitHub/forestsearch`.
2. Confirm the branch is `experimental/mr-development`, HEAD is `d7273caf1919b30e93382af7d2cb328264a5a422`, and `git status --porcelain --untracked-files=no` is empty. Leave the two untracked files under `development_experimental/learner_ci_2026-12-03/gbsg_application_2026-12-04/forest_v02/` untouched.
3. Confirm `packageDescription("forestsearch", lib.loc = "~/R/fs-mr-dev/d7273caf1919")$RemoteSha` is that same commit. Load forestsearch from that library.
4. Copy this file into `dev/tasks/` and commit it alone.

**Gate G0:** any check fails → stop.

## The cases

| Case | Data | Settings |
|:--|:--|:--|
| 1 | `survival::gbsg`, prepared as in `gbsg_example()` | Exactly the forest settings of `gbsg_example("forest")` in `development_experimental/learner_ci_2026-12-03/three_method_installed_ci/examples.R`. Take the data preparation and every setting from that file |
| 2 | Simulated GBSG-based trial, setting h15, ID 20941 (code below) | The same forest settings, with `outcome.name = "y_sim"`, `event.name = "event_sim"`, `treat.name = "treat_sim"` and seed 1026141641. This is the configuration in which the pilot recorded the zero-perturbation failure for this trial |
| 2b | The Case 2 trial | As Case 2, with `hr.threshold = 0.90` and `hr.consistency = 0.80`. Steps 2 and 3 only |

**Banks, both cases:** 5,000 observed, 1,000 first-level and 500 inner draws (Table 4's sizes). The same three matrices go to both routes.

```r
make_banks <- function(seed, n, draws = c(observed = 5000L, star = 1000L, inner = 500L)) {
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(seed)
  s1 <- parallel::nextRNGSubStream(.Random.seed)
  s2 <- parallel::nextRNGSubStream(s1)
  s3 <- parallel::nextRNGSubStream(s2)
  draw <- function(stream, B) {
    assign(".Random.seed", stream, envir = .GlobalEnv)
    matrix(stats::rnorm(n * B), n, B)
  }
  list(observed = draw(s1, draws[["observed"]]), star = draw(s2, draws[["star"]]),
       inner = draw(s3, draws[["inner"]]))
}
# Case 1: make_banks(8316951L, 686L).  Case 2: make_banks(1026141641L, 500L).
```

**Case 2 data.** If `/home/larryleon/Documents/GitHub/fs-post-selection/manuscript_rev2/analyses/gbsg_table3_S7_S9_2026-12-07_v01/results/pools/h15_dgm_v01.rds` exists, read it (read-only) as `dgm`. Otherwise build it with the first four lines below.

```r
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
k   <- calibrate_k_inter(target_hr_harm = 1.5, model = "alt", use_ahr = FALSE)
dgm <- setup_gbsg_dgm(model = "alt", k_inter = k, n_super = 100000L, seed = 8316951L)
dgm <- compute_dgm_cde(dgm)

RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
d <- simulate_from_dgm(dgm, n = 500, analysis_time = 84, cens_adjust = log(1.5),
                       seed = 2026120700L + 20941L)
d$grade3 <- as.integer(d$grade == 3)
observed <- d[, c("id", "y_sim", "event_sim", "treat_sim",
                  "er", "age", "meno", "pgr", "nodes", "size", "grade3")]
rownames(observed) <- NULL
```

**Gate G-data (Case 2):** in Step 1 the native search must select the rule the pilot recorded for this trial: `{er <= 8} & !{meno}`, 65 subjects, 18 control-arm and 27 treated-arm events. Otherwise the trial was not reproduced → stop.

## Phase 1: the steps, for each case

### Step 1: current behaviour (record)

Run the installed `mr_exp_forestsearch_ci()` with the case's settings and the three banks supplied. Record:
- the selected rule, its size, its events by arm and its log hazard ratio;
- the number of candidates in the family the native MR used;
- whether calibration ran, or the reason it did not;
- the intervals for both targets. If calibration ran, add Simultaneous and MR-simultaneous with `fs_ff_simultaneous(result, star)`.

For orientation, not a gate:
- In Case 1 the manuscript reports ER ≤ 0 and tumour size ≤ 35, 61 subjects.
- In Case 2 calibration should stop with the zero-perturbation message.

### Step 2: the native search's inputs and the eligible family

1. Run `forestsearch()` with the same settings and `mr_inference = FALSE`, capturing the arguments of its call to `search_combinations_parallel()`. The selected membership must equal Step 1's.
2. Confirm the captured outcome, event and treatment vectors are the analysis data's, in the same row order. If the order differs, map memberships through the subject ID.
3. For every enumeration index `kk`, evaluate the combination with the native functions and the captured arguments, changing only `disable_effect_floor = TRUE`. Record `kk`, the number of conditions K, the status, and for status 7 the size `n`, the total events `E`, the treated-arm events `d1` and the hazard ratio.
4. **Gate A, the family is the native search's own:**
   - **Tallies:** recode status 7 with `hr <= hr.threshold` as status 6. The eight counts from `n_evaluated` to `n_passed_hr` must then equal those in `find.grps$filter_counts` from the native run.
   - **Effect-screen survivors:** the combinations with status 7 and `hr > hr.threshold` must be exactly the rows of the native `find.grps$out.found$hr.subgroups` (matched on `grp`), with identical `n`, `E` and `d1`, and `HR` equal to 1e-12 relative.
5. **Diagnosis table (record).** Take the Section 9B family: every combination with K between 1 and `maxk` and membership size at least `n.min`. Cross-tabulate it by native status. This shows how many candidates the current MR family holds that the native search excluded, and by which criterion. Record its total beside the family size from Step 1. The native MR drops candidates whose fit fails, so the Step 1 size may be smaller.

### Step 3: the replay rule and its gates

1. **Eligible family E:** the status-7 combinations from Step 2, in enumeration order, with memberships from `get_subgroup_membership()`. Fit it with `fs_ff_fit(data, candidates = E, spec, include_complement = TRUE)`. Record the largest |`fit$beta_sub` − log of the Step 2 hazard ratio|.
   
   **Gate A2:** it is at most 1e-6.
2. **Literal rule.** For a vector `b` of coefficients over E:
   - admit candidate g when `exp(b[g]) > hr.threshold` **and** `round(max(0, 2 * pnorm((b[g] - log(hr.consistency)) / fit$se_sub[g]) - 1), pconsistency.digits) >= pconsistency.threshold`;
   - the winner is the first row after the native `sort_subgroups(…, sg_focus = "maxeffCons")` is applied to the admitted candidates (columns `hr`, `K`, and the others it needs), with E in enumeration order.
   
   Take the four constants from the native run's recorded arguments.
3. **Threshold form.** `select <- fs_ff_selector_threshold(se = fit$se_sub, c_screen = log(hr.threshold), c_cons = log(hr.consistency), p_star = p_eff)`, with `p_eff` from the package's `.fs_pcons_eff(pconsistency.threshold, pconsistency.digits)`.
4. **Gate B, zero perturbation.** With `b = fit$beta_sub`:
   - the distinct memberships the literal rule admits equal the distinct memberships of the native passers, the rows of `grp.consistency$out_sg$result`, matched through their enumeration index `g`;
   - the literal rule's winner has the native winner's membership, `which(grp.consistency$sg.harm.id == 1)`;
   - `select()` returns the same winner.
5. **Gate C, random perturbations.** With `beta_star = fit$beta_sub + crossprod(Psi_sub, banks$observed)`, where `Psi_sub` holds the subgroup columns of `fit$Psi`:
   - the literal rule and `select()` give the same winner, or both none, at every one of the 5,000 draws;
   - use the native `sort_subgroups()` for the ranking step on at least 200 of the draws. A vectorised equivalent may be used for the rest, provided it agrees with `sort_subgroups()` on those 200.
   
   Record how many draws have a winner, and how many have a winner other than the observed one.

### Step 4: end to end on the eligible family

Run, with the same banks as Step 1:

```r
selected <- select(matrix(fit$beta_sub, ncol = 1))
obs   <- fs_ff_observed(fit, select, banks$observed)
cal   <- fs_ff_calibrate(fit, select, banks$star, banks$inner, obs)
sim   <- fs_ff_simultaneous(fit, banks$star, obs, selected)
unadj <- fs_ff_unadjusted(fit, selected)
```

Use the installed documentation for exact arguments. Produce one comparison table per case, on the hazard-ratio scale:

| Target | Procedure | Current route (Step 1): estimate, two-sided 95% interval | Exact route: estimate, two-sided 95% interval |
|:--|:--|:--|:--|

Rows: the selected subgroup and its complement, each with Unadjusted, Simultaneous, MR-simultaneous, MR-IJ normal, MR-IJ calibrated and MR-SE calibrated. Mark a current-route cell "unavailable" with its reason where it has none.

Also record, for the exact route:
- the retained observed draws and the usable calibration roots;
- the IJ sources at both levels;
- the time each call took.

### Step 5: the current family on the same footing (record)

1. Fit the Section 9B family from Step 2 with `fs_ff_fit(…, include_complement = FALSE)` and build the threshold selector on it. This is the current replay's rule: its compiled selector admits `beta >= floor` and takes the first largest (`src/mr_exp_forest_winners.c`).
2. **At zero perturbation:** which candidate does it select? Give its rule, size, events by arm, hazard ratio and its native status from Step 2. In Case 2 this should differ from the native winner, and its native status says which criterion the current replay skipped.
3. **Over the 5,000 observed draws:** the share of draws whose winner is not in the eligible family E.

## Phase 2: report and commit

1. Write `REPORT_fs_exact_replay_poc_v01.md` in the folder, containing:
   - **Outcome first:** for each case run, Gates G-data, A, A2, B and C as PASS or FAIL, and whether the task stopped.
   - **Per case:**
     - the Step 1 record;
     - the diagnosis table;
     - the gate evidence (counts, largest differences);
     - the comparison table;
     - the Step 5 results;
     - timings.
   - **Coverage of the native algorithm.** A table with one row per native step and, for each, how the replay covers it and which gate shows it. The steps are:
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
     - preview sort and truncation;
     - consistency (method, rounding, cutoff);
     - `stop_threshold`;
     - final sort and pick.
     
     Say plainly if any native step is not reproduced.
   - **The four source statements:** confirmed or corrected, with line references.
   - **A short plain-language reading:** does the design work on these cases, and what changed in the intervals?
2. **Copy the report to `~/Downloads/REPORT_fs_exact_replay_poc_v01.md`.**
3. Commit the script, its CSV outputs and the report locally. Do not commit the pool file. Do not push.

## Dispositions

**Authorized:**
- the `dev/tasks/` copy and commit;
- the new folder with one prototype script, its outputs and the report;
- reading the source, and calling internal forestsearch functions in the prototype;
- reading the h15 pool file in fs-post-selection, or rebuilding it;
- Cases 1, 2 and 2b in that order, each only if the one before passed;
- local commits;
- copying the report to `~/Downloads`.

**Not authorized:**
- any change under `R/`, `src/`, `inst/` or `man/`, or to any existing file;
- implementing the fix in the package;
- changing a rule, family or tolerance to pass a gate;
- any simulation beyond the single trial of Case 2;
- changes in fs-post-selection;
- the installed library;
- pushing.
