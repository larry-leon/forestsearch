# REPORT: pressure test of the forest-search route of `mr_exp_forestsearch_ci()`

Task: `dev/tasks/TASK_fs_forest_ci_stress_v03.md` (committed alone as `802c7527`).
Branch `experimental/mr-development`, HEAD at the start `36373c7b`. Build under
test: `~/R/fs-mr-dev/44a7c2c40f02` (`RemoteSha 44a7c2c4…`), used read-only. No
file under `R/`, `inst/`, `src/`, `tests/` or `man/`, and neither `NAMESPACE`
nor `DESCRIPTION`, was changed. Nothing was fixed. Nothing was pushed. Tue 8 –
Wed 9 Dec 2026.

**Phase 0 (Gate G0): PASS.** `pwd` and the top level were both the repository,
on `experimental/mr-development`, HEAD `36373c7b`. The tracked tree was clean.
The library exists and records `RemoteSha 44a7c2c40f028534612192c371400cc0eb617ab6`.
`git diff --quiet 44a7c2c4 HEAD -- R inst src NAMESPACE DESCRIPTION` succeeded.
Phase 0 ended at 21:46. The 8.5-hour cap was 06:16; it was not reached.

## Outcome

| Block | Analyses planned | Completed | With findings | Stopped early | Wall-clock |
|:--|--:|--:|--:|:--|:--|
| E edge cases | about 70 | 48 recorded route analyses (14 cases), plus 252 refusal calls (E9) and 4 harness rechecks | 9 of 48 (F1 ×3, F2 ×4, F3 ×1, F4 ×1) | No. **The early-stop rule was not implemented in the Block E harness** (see Deviations) | 11.8 min (second run) |
| A GBSG settings grid | 489 | 489 (120 natively refused) | 0 | No | 85.7 min |
| B simulated trials | 2,600 stated; 2,800 by the explicit range (see Deviations) | 2,800 | 69 (all F2) | No (2.5%) | 114.9 min |
| D invariance | about 240 runs | 240 runs on 30 trials | 0 | No | 29.8 min (recorded run) |
| C large agreement | 5,000 | 5,000 | 0 | No | 53.1 min |

Every literal-pipeline check agreed with the selector: 0 disagreements at zero
perturbation and 0 in 9,723,000 (A 1,845,000; B 2,800,000; C 5,000,000; E 78,000) perturbed states across Blocks A, B, C and
E. No mismatch error (`mr_exp_forest_mismatch`) occurred on any data the native
search handled normally. D1–D3 were exact (D3 to 1.9e-13 relative).

## Findings

Four distinct kinds. Each has a standalone reproducer under `reproducers/`
that loads only the build under test.

| ID | Block | Check | Inputs | What happened | Analyses | Reproducer |
|:--|:--|:--|:--|:--|--:|:--|
| F1 | E (E10a, E12) | K1 | A candidate with monotone partial likelihood, e.g. a block where every treated event precedes every control event (E10a), or tiny all-event blocks of 8–9 subjects with `n.min = 5`, `d0.min = d1.min = 1` (E12) | The native search admits the candidate with a huge HR (3.5e9; 5.9e9) and `L(HR) = 0`, `U(HR) = Inf`. Assertion A's `rel()` comparison in `mr_exp_exact_forest_ci()` then yields `NA`, and `if (…)` stops with the unnamed "missing value where TRUE/FALSE needed". The stop is not a refusal, mismatch or unreplayable condition | 3 | `reproducers/R1_assertionA_nonfinite_hr_limit.R` |
| F2 | E (E6, E10b, E11a, E11b), B | K4 | Any family in which **some member's induced complement** has a non-finite coefficient or scale. This happens when a complement lacks events in one arm. It arises naturally under heavy censoring and at n = 250 | Simultaneous and MR-simultaneous are unavailable for the **complement** target (10 of 12 rows), even when the selected subgroup's own complement is fitted. `fs_ff_simultaneous()` computes one critical value over the whole complement family, returns `available = FALSE` and NA limits, and has no reason column. The route's own eight rows stay available. In E11b the winner's own complement is unfitted: the route's four complement rows carry "The complement of the selected subgroup has no fitted coordinate." and the two simultaneous rows again have none (6 of 12) | 4 in E; 69 in B | `reproducers/R2_simultaneous_complement_unavailable.R` |
| F3 | E (E8) | K5 | GBSG, Table 4 forest settings, with the minimum banks the route accepts: observed 2, outer 20, inner 2 | All 12 rows are "available", but the complement's MR-IJ calibrated and MR-SE calibrated intervals do not contain their estimate. All 20 studentized roots are negative (q(0.95) = −0.24 for IJ), so `lower_95 = mr − s·q(0.95)` lies above `mr`. Nothing marks the rows | 1 | `reproducers/R3_min_banks_interval_excludes_estimate.R` |
| F4 | E (E7) | K1/K2 | GBSG with `grade3` stored as logical | Native `get_FSdata` refuses by name, but only as a warning ("All confounders must be numeric or factor; offending: 'grade3' (logical)"), and `forestsearch()` returns a bare list (`sg.harm`, `args_call_all`, `error_log`). The route stops with class `mr_exp_forest_mismatch`, "The native search did not complete its candidate enumeration.", without the native reason | 1 | `reproducers/R4_logical_covariate_native_failure.R` |

**Observations** (not counted as findings):

- **O1, native refusal of `hr.consistency > hr.threshold`.** `forestsearch()` stops with "c2 > c1 not allowed for FS" (`R/forestsearch_main.R:141`). This refused 120 of the 480 grid configurations in Block A: `hr.threshold` 0.80 or 0.90 with `hr.consistency = 1.00`. I counted it as a named refusal of an unsupported setting (K1), not a finding. As a consequence, the `has_subgroups` gate cannot bind on any run that reaches the replay (see E13).
- **O2, unknown options.** An option `forestsearch()` does not have (`rmin = 0`, E9b) is forwarded and fails with R's "unused argument (rmin = 0)". The error names the option, but it is not a route refusal.
- **O3, other native named refusals (E9b).** `is.RCT = FALSE` (whose default `ps_method = "grf"` follows) and `ps_method = "glm"` are refused by the native search for survival outcomes, by name. `effect.threshold = 1.1` together with `hr.threshold = 1` gives the native "two spellings … disagree" error.
- **O4, `maxk = 3`.** It is not refused. On GBSG: family 14,463, the Table 4 winner, 12 of 12 available, 0 of 5,000 states disagreeing. Each analysis took about 65 min sequentially (20 min of it the 5,000-state literal check) and about 18 GB of memory.

## Block E: constructed edge cases

Expected behaviour was written to `results/E/expected.csv` before the recorded
run. It was derived from the installed source (`inst/mr-exp/mr_exp_forest_exact.R`,
`R/subgroup_search.R`, `inst/mr-exp/mr_exp_mr_calibration.R`). The first run met
harness bugs: a row builder that failed on error rows, and a column mismatch in
`rbind`. It is kept in `results/E/first_run_harness_bugs/`. Before the recorded
run, two expectations were revised, for the reasons stated in the table:
- E1a: `forestsearch()` refuses `hr.consistency > hr.threshold`.
- E6's prevalence pair: prevalence is checked before size, so it moved to `minp = 18/686`.

Banks were 5,000 / 1,000 / 500 unless stated. K3 used 5,000 states (1,000 in E7).
Two harness corrections were rerun separately:
- `blockE_recheck.R`: the E7 ID comparison had compared transformed IDs with the originals;
- `blockE_recheck_E6.R`: E6's unavailable rows had not been kept.

| Case | Variant | Expected (from source) | What happened | Verdict |
|:--|:--|:--|:--|:--|
| E1 | a GBSG, `hr.threshold = hr.consistency = 3` | No selection: 8 rows unavailable, reason "The native search selected no subgroup."; no calibration; assertions pass | As expected | PASS |
| E1 | b constructed null data, `hr.threshold = 1.25` | Same | As expected (family 48) | PASS |
| E1 | c GBSG, `pconsistency.threshold = 1` | Same | As expected (0 admitted at zero) | PASS |
| E1 | d GBSG, `hr.consistency = 50` (closed gate) | `forestsearch()` refuses `hr.consistency > hr.threshold` by name | Native named refusal "c2 > c1 not allowed for FS" | PASS (native refusal) |
| E2 | constructed, one harm block | One admitted candidate; calibrated; 12 of 12 | 1 admitted, winner `{h}` (100), 12 of 12 | PASS |
| E3 | GBSG + `grade3b = grade3` | Identical memberships under two labels; removal keeps the first; winner membership = Table 4 winner | Winner `{er <= 0} & {size <= 35}` (61), same members; removal acted at zero and in 4,977 of 5,000 states; changed no winner; 0 K3 disagreements | PASS |
| E4 | replicated outcome blocks a / b | Keys coincide at zero; removal acts there; K3 holds | Removal acted at zero and in 9 of 5,000 states; changed no winner; 0 K3 disagreements | PASS |
| E5 | a duplicated column | Identical perturbed coefficients at every state | 244 of 244 key-sharing pairs have identical influence columns; 0 of 5,000 states disagree | PASS |
| E5 | b forced exact tie, different memberships (E4) | Selector = literal; the earlier candidate wins | 0 of 5,000 disagree; original `a` selected in 4,998, replica never | PASS |
| E6 | GBSG + boundary columns | n.min 60 → 4, 61 → passes; d0 9 → 3, 10 → passes; d1 9 → 3, 10 → passes; rmin 5 removed → 2, 6 → not 2; prevalence 17/686 → 1, 18/686 → passes prevalence (then 3) | All ten statuses as expected (`results/E/E6_boundary_status.csv`); assertions A and B pass; 0 K3 disagreements. Complement Simultaneous and MR-simultaneous unavailable (10 of 12), no route reason (finding F2) | Boundaries PASS; FINDING F2 |
| E7 | covariate with missing values (5 NA in `nodes`) | No NA handling in the route; native handling decides; either an unnamed error or an alignment mismatch | Runs cleanly; same winner and members as base; assertions pass. The expectation was wrong: the native preparation keeps the rows | PASS |
| E7 | `meno` factor; `grade3`, `age` integer | Run; same winner | As expected | PASS |
| E7 | `grade3` logical | Run; same winner | Native `get_FSdata` refuses (warning "All confounders must be numeric or factor; offending: 'grade3' (logical)") and returns a bare list; the route stops with `mr_exp_forest_mismatch` "The native search did not complete its candidate enumeration." without the native reason | FINDING F4 |
| E7 | treatment integer; treatment double | Run; same winner | As expected | PASS |
| E7 | non-sequential numeric IDs; character IDs | Run; same winner | Same rows as base, `subject_id` equals the data's IDs, 12 of 12 (`results/E/E7_ids_recheck.csv`; the first run's ID comparison was a harness bug) | PASS |
| E7 | rows sorted by time | Run; same members by ID | As expected | PASS |
| E7 | duplicated IDs | Alignment error "subject identifiers are not unique" | As expected (class `mr_exp_forest_mismatch`) | PASS |
| E8 | minimum banks 2 / 20 / 2 | Run | Runs, 12 of 12 "available", but the complement's MR-IJ and MR-SE calibrated intervals exclude their estimate (all roots negative) | FINDING F3 |
| E8 | row names in the wrong order (observed, outer, inner) | Named errors | As expected, each names the bank | PASS |
| E8 | NA and Inf entries (each bank) | Validator error | As expected ("must be a finite numeric matrix") | PASS |
| E9 | 22 refused settings alone and 229 pairs, plus `m1.threshold` with `pconsistency.threshold = 0` | Class `mr_exp_forest_refusal`, naming the (first) setting | 252 of 252 (`results/E/E9_refusals.csv`) | PASS |
| E9b | probe: settings not on the refusal list | Not specified by the task | `n.min = NULL`, `use_twostage = FALSE`, `collapse_cuts = FALSE`, `pconsistency.digits = 3`, `minp = 0.1`: run, assertions pass, 12 of 12. `is.RCT = FALSE` and `ps_method`: native named refusals (propensity adjustment not implemented for survival). `effect.threshold = 1.1` with `hr.threshold = 1`: native named error (conflicting spellings). `rmin = 0`: R's "unused argument (rmin = 0)" (observation O2) | Recorded |
| E10 | a monotone-likelihood block | `mr_exp_forest_unreplayable` if a family fit is non-finite; not expected to be constructible | The native search admits the block with HR 3.5e9, `L(HR) = 0`, `U(HR) = Inf`; the route then stops in Assertion A with the unnamed "missing value where TRUE/FALSE needed" | FINDING F1 |
| E10 | b status 5 (existence: no treated events, `d1.min = 0`) | Status 5 with the floor off and natively; Assertion A passes | 1 status-5 combination (both); Assertion A and B pass; 0 K3 disagreements. Complement simultaneous rows unavailable without a reason (F2) | Status-5 path PASS; FINDING F2 |
| E11 | a no control-arm events outside block h | Record | Winner `{c2}` (210), not h; its complement has 35 control events and is fitted; one family complement is non-finite, so complement Simultaneous and MR-simultaneous are unavailable without a reason (10 of 12) | Recorded; FINDING F2 |
| E11 | b no treated-arm events outside h | Record | Winner `{h}` (150); its complement has 0 treated events, `beta_comp` NA; the four route complement rows carry "The complement of the selected subgroup has no fitted coordinate."; both complement simultaneous rows NA without a reason; 6 of 12 | Recorded (route reasons present; simultaneous part is F2) |
| E12 | constructed n = 160, `n.min = 5`, `d0.min = d1.min = 1`, pcons 0.90 and 0.50 | N.x < 10 acts; K2, K3 hold | Tiny all-event blocks (n 8, 9) pass natively with `U(HR) = Inf`; the route stops in Assertion A (F1), so the rule could not be checked on these data | FINDING F1 |
| E12 | GBSG `n.min = 5`, `d0.min = d1.min = 2`, pcons 0.90 / 0.50 | Same | Family 1,882; the rule removed a candidate in 1,531 and 3,773 of 5,000 perturbed states (none at zero); 0 K3 disagreements; assertions pass | PASS |
| E13 | gate and inclusive re-filter on real-scale data | With `pconsistency.threshold > 0` any passer has `HR > hr.consistency`, so it opens the gate itself; with the same `hr.threshold` in both stages the inclusive re-filter never binds after the strict screen. And `forestsearch()` refuses `hr.consistency > hr.threshold`, so the gate can never bind on a run that reaches the replay | Block A: 0 states (zero or perturbed) at which either step changed a winner (see Block A) | PASS |

## Blocks A and B, by setting or cell

Columns:
- **identified**: count, and rate among analyses that ran;
- **family**: median (range);
- **K4 12/12**: analyses with all 12 rows available / analyses calibrated;
- **literal disagree**: zero-state disagreements, and perturbed states disagreeing / states checked;
- **dup acted**: states where near-duplicate removal acted, at zero perturbation and at perturbed states;
- **dup changed winner**: states where removal changed the winner;
- **gate / re-filter changed**: states where the `has_subgroups` gate or the inclusive consistency-stage re-filter changed the winner, computed by rerunning the rule with each step switched off;
- **N<10 acted**: states where the `N.x < 10` rule removed an otherwise-admitted candidate.

Block A used 5,000 perturbed states per configuration, including those without
an identified subgroup. Block B used 1,000.

### Block A by setting

By group:

| group | analyses | refusals | errors | identified | family | K4 12/12 | K4 fail | K5 fail | literal disagree (zero; states) | dup acted (zero; states) | dup changed winner | gate / re-filter changed | N<10 acted | findings |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| grid | 480 | 120 | 0 | 360 (100%) | 618 (60-1679) | 360 / 360 | 0 | 0 | 0; 0 of 1,800,000 | 120; 662,137 | 0 | 0 / 0 | 0 | 0 |
| maxk3 | 4 | 0 | 0 | 4 (100%) | 14463 (14463-14463) | 4 / 4 | 0 | 0 | 0; 0 of    20,000 | 4;  20,000 | 0 | 0 / 0 | 0 | 0 |
| m1_p25 | 1 | 0 | 0 | 1 (100%) | 250 (250-250) | 1 / 1 | 0 | 0 | 0; 0 of     5,000 | 1;   3,461 | 0 | 0 / 0 | 0 | 0 |
| m1_p50 | 1 | 0 | 0 | 1 (100%) | 492 (492-492) | 1 / 1 | 0 | 0 | 0; 0 of     5,000 | 1;   3,717 | 0 | 0 / 0 | 0 | 0 |
| m1_p75 | 1 | 0 | 0 | 1 (100%) | 781 (781-781) | 1 / 1 | 0 | 0 | 0; 0 of     5,000 | 1;   3,789 | 0 | 0 / 0 | 0 | 0 |
| cuts20_table4 | 1 | 0 | 0 | 1 (100%) | 3099 (3099-3099) | 1 / 1 | 0 | 0 | 0; 0 of     5,000 | 1;   4,962 | 0 | 0 / 0 | 0 | 0 |
| cuts20_0.90/0.80 | 1 | 0 | 0 | 1 (100%) | 3099 (3099-3099) | 1 / 1 | 0 | 0 | 0; 0 of     5,000 | 1;   4,985 | 0 | 0 / 0 | 0 | 0 |

By n.min (480-configuration grid):

| n.min | analyses | refusals | errors | identified | family | K4 12/12 | K4 fail | K5 fail | literal disagree (zero; states) | dup acted (zero; states) | dup changed winner | gate / re-filter changed | N<10 acted | findings |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| 40 | 96 | 24 | 0 | 72 (100%) | 641 (60-1679) | 72 / 72 | 0 | 0 | 0; 0 of 360,000 | 24; 133,363 | 0 | 0 / 0 | 0 | 0 |
| 50 | 96 | 24 | 0 | 72 (100%) | 640.5 (60-1629) | 72 / 72 | 0 | 0 | 0; 0 of 360,000 | 24; 133,394 | 0 | 0 / 0 | 0 | 0 |
| 60 | 96 | 24 | 0 | 72 (100%) | 638 (60-1572) | 72 / 72 | 0 | 0 | 0; 0 of 360,000 | 24; 133,537 | 0 | 0 / 0 | 0 | 0 |
| 70 | 96 | 24 | 0 | 72 (100%) | 630 (60-1480) | 72 / 72 | 0 | 0 | 0; 0 of 360,000 | 24; 130,771 | 0 | 0 / 0 | 0 | 0 |
| 80 | 96 | 24 | 0 | 72 (100%) | 617 (60-1421) | 72 / 72 | 0 | 0 | 0; 0 of 360,000 | 24; 131,072 | 0 | 0 / 0 | 0 | 0 |

By d0.min (480-configuration grid):

| d0.min | analyses | refusals | errors | identified | family | K4 12/12 | K4 fail | K5 fail | literal disagree (zero; states) | dup acted (zero; states) | dup changed winner | gate / re-filter changed | N<10 acted | findings |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| 5 | 160 | 40 | 0 | 120 (100%) | 743.5 (64-1679) | 120 / 120 | 0 | 0 | 0; 0 of 600,000 | 40; 226,010 | 0 | 0 / 0 | 0 | 0 |
| 10 | 160 | 40 | 0 | 120 (100%) | 693 (63-1448) | 120 / 120 | 0 | 0 | 0; 0 of 600,000 | 40; 218,221 | 0 | 0 / 0 | 0 | 0 |
| 15 | 160 | 40 | 0 | 120 (100%) | 615 (60-1216) | 120 / 120 | 0 | 0 | 0; 0 of 600,000 | 40; 217,906 | 0 | 0 / 0 | 0 | 0 |

By hr.threshold (480-configuration grid):

| hr.threshold | analyses | refusals | errors | identified | family | K4 12/12 | K4 fail | K5 fail | literal disagree (zero; states) | dup acted (zero; states) | dup changed winner | gate / re-filter changed | N<10 acted | findings |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| 0.8 | 120 | 60 | 0 | 60 (100%) | 618 (60-1679) | 60 / 60 | 0 | 0 | 0; 0 of 300,000 | 30; 147,529 | 0 | 0 / 0 | 0 | 0 |
| 0.9 | 120 | 60 | 0 | 60 (100%) | 618 (60-1679) | 60 / 60 | 0 | 0 | 0; 0 of 300,000 | 30; 139,495 | 0 | 0 / 0 | 0 | 0 |
| 1 | 120 | 0 | 0 | 120 (100%) | 618 (60-1679) | 120 / 120 | 0 | 0 | 0; 0 of 600,000 | 60; 245,983 | 0 | 0 / 0 | 0 | 0 |
| 1.25 | 120 | 0 | 0 | 120 (100%) | 618 (60-1679) | 120 / 120 | 0 | 0 | 0; 0 of 600,000 | 0; 129,130 | 0 | 0 / 0 | 0 | 0 |

By pair (480-configuration grid):

| pair | analyses | refusals | errors | identified | family | K4 12/12 | K4 fail | K5 fail | literal disagree (zero; states) | dup acted (zero; states) | dup changed winner | gate / re-filter changed | N<10 acted | findings |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| 1/0.9 | 120 | 60 | 0 | 60 (100%) | 618 (60-1679) | 60 / 60 | 0 | 0 | 0; 0 of 300,000 | 15;  93,664 | 0 | 0 / 0 | 0 | 0 |
| 0.8/0.9 | 120 | 0 | 0 | 120 (100%) | 618 (60-1679) | 120 / 120 | 0 | 0 | 0; 0 of 600,000 | 45; 237,517 | 0 | 0 / 0 | 0 | 0 |
| 1/0.8 | 120 | 60 | 0 | 60 (100%) | 618 (60-1679) | 60 / 60 | 0 | 0 | 0; 0 of 300,000 | 15;  93,691 | 0 | 0 / 0 | 0 | 0 |
| 0.8/0.7 | 120 | 0 | 0 | 120 (100%) | 618 (60-1679) | 120 / 120 | 0 | 0 | 0; 0 of 600,000 | 45; 237,265 | 0 | 0 / 0 | 0 | 0 |

By maxk (480-configuration grid):

| maxk | analyses | refusals | errors | identified | family | K4 12/12 | K4 fail | K5 fail | literal disagree (zero; states) | dup acted (zero; states) | dup changed winner | gate / re-filter changed | N<10 acted | findings |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| 1 | 240 | 60 | 0 | 180 (100%) | 63 (60-66) | 180 / 180 | 0 | 0 | 0; 0 of 900,000 | 0;       0 | 0 | 0 / 0 | 0 | 0 |
| 2 | 240 | 60 | 0 | 180 (100%) | 1410 (1170-1679) | 180 / 180 | 0 | 0 | 0; 0 of 900,000 | 120; 662,137 | 0 | 0 / 0 | 0 | 0 |

### Block B by cell

| pool / n / censoring / thresholds / m1 | analyses | refusals | errors | identified | family | K4 12/12 | K4 fail | K5 fail | literal disagree (zero; states) | dup acted (zero; states) | dup changed winner | gate / re-filter changed | N<10 acted | findings |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| h10 / 250 / base / 0.90/0.80 / - | 100 | 0 | 0 | 52 (52%) | 876.5 (747-1011) | 52 / 52 | 0 | 0 | 0; 0 of 100,000 | 66; 77,076 | 0 | 0 / 0 | 0 | 0 |
| h10 / 250 / base / 1/1 / - | 100 | 0 | 0 | 16 (16%) | 876.5 (747-1011) | 16 / 16 | 0 | 0 | 0; 0 of 100,000 | 50; 66,861 | 0 | 0 / 0 | 0 | 0 |
| h10 / 250 / heavy / 0.90/0.80 / - | 100 | 0 | 0 | 35 (35%) | 469 (216-731) | 23 / 35 | 12 | 0 | 0; 0 of 100,000 | 47; 57,575 | 0 | 0 / 0 | 0 | 12 |
| h10 / 250 / heavy / 1/1 / - | 100 | 0 | 0 | 13 (13%) | 469 (216-731) | 8 / 13 | 5 | 0 | 0; 0 of 100,000 | 39; 49,129 | 0 | 0 / 0 | 0 | 5 |
| h10 / 500 / base / 0.90/0.80 / - | 100 | 0 | 0 | 71 (71%) | 1418 (1257-1550) | 71 / 71 | 0 | 0 | 0; 0 of 100,000 | 68; 80,662 | 0 | 0 / 0 | 0 | 0 |
| h10 / 500 / base / 0.90/0.80 / m1 | 100 | 0 | 0 | 69 (69%) | 481.5 (297-717) | 69 / 69 | 0 | 0 | 0; 0 of 100,000 | 49; 59,139 | 0 | 0 / 0 | 0 | 0 |
| h10 / 500 / base / 1/1 / - | 100 | 0 | 0 | 32 (32%) | 1418 (1257-1550) | 32 / 32 | 0 | 0 | 0; 0 of 100,000 | 46; 67,927 | 0 | 0 / 0 | 0 | 0 |
| h10 / 500 / heavy / 0.90/0.80 / - | 100 | 0 | 0 | 62 (62%) | 1061.5 (779-1282) | 60 / 62 | 2 | 0 | 0; 0 of 100,000 | 72; 83,094 | 0 | 0 / 0 | 0 | 2 |
| h10 / 500 / heavy / 0.90/0.80 / m1 | 100 | 0 | 0 | 54 (54%) | 263 (2-862) | 54 / 54 | 0 | 0 | 0; 0 of 100,000 | 46; 55,753 | 0 | 0 / 0 | 0 | 0 |
| h10 / 500 / heavy / 1/1 / - | 100 | 0 | 0 | 22 (22%) | 1061.5 (779-1282) | 21 / 22 | 1 | 0 | 0; 0 of 100,000 | 63; 74,505 | 0 | 0 / 0 | 0 | 1 |
| h10 / 1000 / base / 0.90/0.80 / - | 100 | 0 | 0 | 82 (82%) | 1733.5 (1549-1873) | 82 / 82 | 0 | 0 | 0; 0 of 100,000 | 62; 78,285 | 0 | 0 / 0 | 0 | 0 |
| h10 / 1000 / base / 1/1 / - | 100 | 0 | 0 | 43 (43%) | 1733.5 (1549-1873) | 43 / 43 | 0 | 0 | 0; 0 of 100,000 | 43; 61,791 | 0 | 0 / 0 | 0 | 0 |
| h10 / 1000 / heavy / 0.90/0.80 / - | 100 | 0 | 0 | 73 (73%) | 1523 (1334-1706) | 73 / 73 | 0 | 0 | 0; 0 of 100,000 | 71; 83,441 | 0 | 0 / 0 | 0 | 0 |
| h10 / 1000 / heavy / 1/1 / - | 100 | 0 | 0 | 31 (31%) | 1523 (1334-1706) | 31 / 31 | 0 | 0 | 0; 0 of 100,000 | 54; 72,081 | 0 | 0 / 0 | 0 | 0 |
| h15 / 250 / base / 0.90/0.80 / - | 100 | 0 | 0 | 69 (69%) | 879 (689-1051) | 65 / 69 | 4 | 0 | 0; 0 of 100,000 | 76; 81,654 | 0 | 0 / 0 | 0 | 4 |
| h15 / 250 / base / 1/1 / - | 100 | 0 | 0 | 37 (37%) | 879 (689-1051) | 36 / 37 | 1 | 0 | 0; 0 of 100,000 | 63; 73,615 | 0 | 0 / 0 | 0 | 1 |
| h15 / 250 / heavy / 0.90/0.80 / - | 100 | 0 | 0 | 50 (50%) | 513 (1-815) | 29 / 50 | 21 | 0 | 0; 0 of 100,000 | 67; 68,912 | 0 | 0 / 0 | 0 | 21 |
| h15 / 250 / heavy / 1/1 / - | 100 | 0 | 0 | 24 (24%) | 513 (1-815) | 17 / 24 | 7 | 0 | 0; 0 of 100,000 | 52; 61,553 | 0 | 0 / 0 | 0 | 7 |
| h15 / 500 / base / 0.90/0.80 / - | 100 | 0 | 0 | 94 (94%) | 1414.5 (1240-1531) | 94 / 94 | 0 | 0 | 0; 0 of 100,000 | 74; 86,412 | 0 | 0 / 0 | 0 | 0 |
| h15 / 500 / base / 0.90/0.80 / m1 | 100 | 0 | 0 | 92 (92%) | 492.5 (301-711) | 92 / 92 | 0 | 0 | 0; 0 of 100,000 | 67; 70,813 | 0 | 0 / 0 | 0 | 0 |
| h15 / 500 / base / 1/1 / - | 100 | 0 | 0 | 65 (65%) | 1414.5 (1240-1531) | 65 / 65 | 0 | 0 | 0; 0 of 100,000 | 63; 76,092 | 0 | 0 / 0 | 0 | 0 |
| h15 / 500 / heavy / 0.90/0.80 / - | 100 | 0 | 0 | 86 (86%) | 1117 (771-1304) | 77 / 86 | 9 | 0 | 0; 0 of 100,000 | 85; 88,848 | 0 | 0 / 0 | 0 | 9 |
| h15 / 500 / heavy / 0.90/0.80 / m1 | 100 | 0 | 0 | 84 (84%) | 261.5 (4-794) | 84 / 84 | 0 | 0 | 0; 0 of 100,000 | 70; 67,255 | 0 | 0 / 0 | 0 | 0 |
| h15 / 500 / heavy / 1/1 / - | 100 | 0 | 0 | 59 (59%) | 1117 (771-1304) | 54 / 59 | 5 | 0 | 0; 0 of 100,000 | 77; 82,036 | 0 | 0 / 0 | 0 | 5 |
| h15 / 1000 / base / 0.90/0.80 / - | 100 | 0 | 0 | 99 (99%) | 1739 (1558-1874) | 99 / 99 | 0 | 0 | 0; 0 of 100,000 | 80; 86,214 | 0 | 0 / 0 | 0 | 0 |
| h15 / 1000 / base / 1/1 / - | 100 | 0 | 0 | 85 (85%) | 1739 (1558-1874) | 85 / 85 | 0 | 0 | 0; 0 of 100,000 | 57; 72,700 | 0 | 0 / 0 | 0 | 0 |
| h15 / 1000 / heavy / 0.90/0.80 / - | 100 | 0 | 0 | 99 (99%) | 1537.5 (1334-1666) | 98 / 99 | 1 | 0 | 0; 0 of 100,000 | 82; 89,608 | 0 | 0 / 0 | 0 | 1 |
| h15 / 1000 / heavy / 1/1 / - | 100 | 0 | 0 | 80 (80%) | 1537.5 (1334-1666) | 79 / 80 | 1 | 0 | 0; 0 of 100,000 | 67; 80,369 | 0 | 0 / 0 | 0 | 1 |

**E13.** Neither the gate nor the inclusive re-filter changed a winner, at zero
perturbation or at any perturbed state, in Blocks A, B or C. This is as the
source implies:
- With `pconsistency.threshold > 0`, a consistency passer needs `b > log(hr.consistency)`, so it opens the gate itself.
- With the same `hr.threshold` in both stages, the inclusive re-filter (`HR >= hr.threshold`) cannot remove anything after the strict screen (`HR > hr.threshold`).
- The configurations that could make the gate bind (`hr.consistency > hr.threshold`) are refused by `forestsearch()` (O1).

**Block A notes.**
- Every non-refused configuration identified a subgroup. The winners were:
  - `{er <= 0}` (82 subjects) in 216 configurations;
  - `{er <= 0} & {size <= 35}` (61) in 117;
  - `{er <= 0} & {pgr <= 26}` (75) in 36.
- The family does not depend on `hr.threshold` or the consistency pair, because it is taken with the effect floor off.
- The `m1.threshold` percentiles of the Table 4 family's treated-arm medians (941 of 1,410 candidates with a finite median) were 38.87, 59.37 and 66.30 months. They gave families of 250, 492 and 781.

**Block B notes.**
- **Censoring.** The heavier value is `cens_adjust = log(0.55)`, from a pilot on trials 50001–50020 and 60001–60020 at n = 500 (`results/B/censoring_pilot.csv`): log(0.6) left 53–55% of the baseline events and log(0.5) left 44–46%.
- **`m1.threshold`.** It was set to the median of the trial's replay-family treated-arm medians (finite values), taken from a family-stage run of the same trial.
- **Findings.** The only finding kind in Block B is F2, concentrated where events are scarce. In h15, n = 250, heavy censoring at 0.90 / 0.80, 21 of 50 identified trials have it.

## Block B sizing

`results/B/B_sizing.txt`. Phase 1 ran the first 10 trials of every cell,
including the `m1.threshold` extras: 280 analyses in 13.1 min with 54 workers.
- Projected Block B total at 100 trials per cell: **1.84 h**.
- At 50 trials per cell: 0.94 h.

The projection is under 3.5 h, so **the sizing rule did not apply**; 100 trials
per cell were run. The actual wall-clock was 114.9 min.

## Block D: invariance and reproducibility

The trials were the first 15 identified per pool (by ID) at n = 500, 0.90 / 0.80,
baseline censoring: `results/D/D_trials.csv`. They used full banks.

Excluded from `identical()`:
- the fields that record timings: `analysis$find.grps$time_search` and `analysis$minutes_all`;
- `analysis$args_call_all$max.minutes`, a deprecated argument caught by the same pattern and equal in all runs;
- process IDs (`parallel_dispatch` attributes);
- for D2 only, the recorded `parallel_args`, which is the configuration under test.

Closures were compared by formals, body and their parameter list `P`. Multisession
workers were confirmed to load the build under test (`results/D/D_worker_check.txt`).

| Check | Runs | Result | Largest difference |
|:--|--:|:--|:--|
| D1 repeat (sequential, same call twice) | 30 | 30 of 30 `identical()` | 0 |
| D2 1 worker (multisession) vs sequential | 30 | 30 of 30 `identical()` | 0 |
| D2 8 workers vs sequential | 30 | 30 of 30 `identical()` | 0 |
| D2 30 workers vs sequential | 30 | 30 of 30 `identical()` | 0 |
| D3 row permutations (3 per trial, banks permuted alike) | 90 | Selected membership (by ID) identical in 90 of 90; all estimates and limits agree | 1.9e-13 relative (1.6e-15 absolute) |

## Timings

| Call | Time |
|:--|:--|
| Block E, Block A maxk ≤ 2, Block B | 54–60 concurrent analyses, each sequential within itself |
| GBSG (n = 686), maxk 1 / 2, full route, identified, 5,000 K3 states | median 34 s / 273 s per analysis (A) |
| GBSG, maxk 3 | 3,887–4,023 s per analysis (A481–A484); the 5,000-state literal check took 1,175–1,296 s of it |

### Timings per call by trial size (Block B, 54 concurrent analyses)

| n | analyses | identified: median s (IQR) | not identified: median s | K3 literal, identified: median s | native search: median s |
|:--|:--|:--|:--|:--|:--|
| 250 | 800 | 98 (73-120) | 26 | 18.3 | 2.9 |
| 500 | 1200 | 130 (74-172) | 38 | 18.8 | 3.7 |
| 1000 | 800 | 300 (266-334) | 73 | 23.4 | 5.3 |

Block C (family-and-assertion stage only, 1,000 states, 60 concurrent): median 21.7 s per analysis (IQR 20.5–23.0; identified 22.3 s, not identified 20.8 s), of which the 1,000-state literal check took a median 11.6 s.

## Block C: large agreement run

Stage-only analyses (family, Assertions A and B, K3 at zero and at 1,000 perturbed states; no calibration, so K4/K5 are not assessed).

| pool / thresholds | analyses | refusals | errors | identified | family | literal disagree (zero; states) | dup acted (zero; states) | dup changed winner | gate / re-filter changed | N<10 acted | findings |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| h10 / 0.90/0.80 | 1250 | 0 | 0 | 914 (73%) | 1412 (1146-1633) | 0; 0 of 1,250,000 | 816; 1,020,950 | 0 | 0 / 0 | 0 | 0 |
| h10 / 1/1 | 1250 | 0 | 0 | 324 (26%) | 1412 (1146-1633) | 0; 0 of 1,250,000 | 554;   855,565 | 0 | 0 / 0 | 0 | 0 |
| h15 / 0.90/0.80 | 1250 | 0 | 0 | 1160 (93%) | 1414 (1159-1580) | 0; 0 of 1,250,000 | 1019; 1,102,772 | 0 | 0 / 0 | 0 | 0 |
| h15 / 1/1 | 1250 | 0 | 0 | 781 (62%) | 1414 (1159-1580) | 0; 0 of 1,250,000 | 799;   977,084 | 0 | 0 / 0 | 0 | 0 |

## Deviations from the task

- **Block E early-stop.** 9 of the 48 recorded Block E route analyses produced findings, above the 10% rule. The Block E harness ran all cases concurrently and did not implement the rule, so every case ran. If the 252 E9 refusal calls are counted as analyses, the rate is 3%. The other blocks implemented the rule (a stop flag when findings exceeded 10% of the planned count); none reached it.
- **Block order.** Block B was launched at 22:30, while six Block A configurations were still running: the four `maxk = 3` runs (about 65 min each) and the two 20-cut runs. B used 54 workers so that the total stayed at 60. A finished at 23:35. D and C each started after the previous block had finished.
- **Block B count.** "In the n = 500 cells at 0.90 / 0.80, also run a second analysis" covers 4 cells (2 pools × 2 censoring levels), that is 400 analyses, while the task states 200 (total 2,600). The explicit range was run: 2,800 analyses. I noticed the discrepancy during the run, not before launch.
- **Block D restarts.** The first two launches of Block D (00:25 and 00:33) stopped at harness bugs before any comparison was recorded:
  - the sanitiser indexed data.tables by row;
  - `find.grps$time_search` was not in the timing pattern, and the `sed` that should have added it did not match.

  Their logs are in `results/D/first_run_harness_bug/`.
- **Block E data streams.** The constructed data in a case drawn after an analysis in the same case use the L'Ecuyer-CMRG generator (set by the bank construction), not Mersenne-Twister. The reproducers set the generator explicitly.

## Plain-language reading

On every input the native search handles normally, the fixed forest-search route
did what it claims:
- It reproduced the native search exactly: assertions A and B held everywhere they were reached.
- Its fast selector agreed with the literal native pipeline at every one of about 9.7 million perturbed states, including states where near-duplicate removal acted and the `N.x < 10` rule removed candidates.
- Its results did not depend on worker count, row order or repetition.
- Every refused setting was refused by name.

The weak points are at the edges and are of two kinds.
- **The route's own error handling.**
  - A candidate the native search admits with an infinite confidence limit crashes Assertion A with an unnamed error (F1).
  - A native data-preparation refusal is reported as a generic mismatch without its reason (F4).
- **Availability of the simultaneous bands for the complement.**
  - The complement-family simultaneous band is lost, without a stated reason, whenever any one candidate's complement cannot be fitted (F2). This is not rare under heavy censoring or at n = 250.
  - The minimum bank sizes the route accepts can produce calibrated intervals that exclude their own estimate without any flag (F3).

## Not covered

- **F1 hides the `N.x < 10` check on constructed data.** On the constructed E12 data, F1 stopped the route before the rule could be checked. The rule was exercised on GBSG with `n.min = 5` instead: it acted in 1,531 and 3,773 of 5,000 perturbed states, with K3 holding. It never acted in Blocks A–C (`n.min >= 40`).
- **E10a, a non-finite family fit (`mr_exp_forest_unreplayable`).** It could not be constructed: status-7 candidates pass `coxph()`, and `fs_ff_fit()` uses the same Cox route. The monotone-likelihood attempt instead hit F1 in Assertion A.
- **E10b used the existence rule only** (status 5 with `d1.min = 0`). A `survfit()` failure was not constructed.
- **The gate and the re-filter** cannot change a winner on any run that passes `forestsearch()`'s own argument checks (E13, O1). They remain covered only by the constructed tests of the replay fix.
- **K3 for `m1.threshold`.** It compares the selector with the literal pipeline on the m1-filtered family (`m1_threshold = Inf` in the literal call). The literal gate over candidates the m1 filter removed was not replayed; with `pconsistency.threshold > 0` it cannot matter (E13 argument).
- **Block D used one design point** (n = 500, 0.90 / 0.80, baseline censoring) and calibration banks of 5,000 / 1,000 / 500.
- **Raw per-analysis outputs are not committed**: about 1.7 GB in `results/D/runs/`, and the per-analysis RDS files in `results/{A,B,C,E}/rows/`, together above 100 MB. They are listed under "Files". After the run they were moved out of the repository to `~/fs_stress_raw/forest_ci_stress_2026-12-08/`, with the same layout.

## Files

All paths are relative to `development_experimental/forest_ci_stress_2026-12-08/`.

| Path | What | Committed |
|:--|:--|:--|
| `common.R` | Harness: data, settings, banks, `analyze()` with K1–K5 and records, incremental saving | yes |
| `blockE.R`, `blockE_recheck.R`, `blockE_recheck_E6.R` | Block E and its harness rechecks | yes |
| `blockA.R`, `blockB.R`, `blockD.R`, `blockC.R`, `censoring_pilot.R` | Blocks A, B, D, C and the censoring pilot | yes |
| `summarize.R`, `report_tables.R` | Summary tables | yes |
| `reproducers/R1`–`R4` | Standalone reproducers of F1–F4 | yes |
| `results/E/` | `expected.csv`, `E_results.csv`, `E6_boundary_status.csv`, `E6_unavailable_recheck.csv`, `E7_ids_recheck.csv`, `E9_refusals.csv`, first-run record | yes (except `rows/`, `cases/`) |
| `results/A/`, `results/B/`, `results/C/` | `*_analyses.csv` (one row per analysis), `*_intervals.csv`, `*_summary_*.csv`, `*_findings.csv`, sizing and timing | yes (except `rows/`, `findings/`) |
| `results/D/` | `D_results.csv`, `D_trials.csv`, `D_excluded_fields.txt`, `D_worker_check.txt`, timing, first-run logs | yes (except `runs/`, 1.7 GB) |
| `results/report_tables.md`, `results/tables_*.md` | Generated tables | yes |
| `logs/` | Run logs and schedule notes | yes |
| `results/*/rows/`, `results/*/findings/`, `results/E/cases/`, `results/D/runs/` | Raw per-analysis RDS; moved to `~/fs_stress_raw/forest_ci_stress_2026-12-08/` (same layout) | **no** |
