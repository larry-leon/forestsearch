# TASK: pressure-test the fixed forest-search route of `mr_exp_forestsearch_ci()` (v03)

| | |
|:--|:--|
| Date | Tue 8 Dec 2026 |
| **Session must already be in** | **`/home/larryleon/Documents/GitHub/forestsearch`**. If it is not, stop and say so. Do not change directory or start another session |
| Repository | forestsearch, branch `experimental/mr-development`, current HEAD (record it) |
| Build under test | `~/R/fs-mr-dev/44a7c2c40f02` (`RemoteSha` `44a7c2c4…`), read-only |
| Supersedes | `TASK_fs_forest_ci_stress_v01.md` and `_v02.md`, neither started. Do not run them |
| Approved by | Larry, by sending this task's kickoff. That approves the compute below |

## What changed from v02

- **Phase 0** no longer requires HEAD `b198de93`; the repository has moved on since. It checks instead that no package code has changed since the installed build's commit `44a7c2c4`, so the source read matches the build tested.
- **Draws are stated:** every full-route analysis uses 5,000 observed, 1,000 first-level and 500 inner draws.
- **Time estimates use today's measurements:** in the GBSG production run (n = 500, 60 workers, 500 inner draws), a trial that identified a subgroup took a median of 212 s, and one that did not took 30 s. Block B has a sizing rule so that Blocks D and C still run.

## Input

`~/Downloads/TASK_fs_forest_ci_stress_v03.md` (this file).

## Purpose

Larry wants the fixed forest-search route pressure-tested overnight: edge cases, unusual settings, unusual data and scale. The aim is to find any input where the route:
- errors without a named refusal;
- disagrees with the native search;
- disagrees with the literal pipeline;
- depends on things it should not, such as worker count, row order or a repeated call;
- leaves a procedure unavailable without a stated reason.

**This task changes no package code.** It writes test scripts and records findings. It fixes nothing.

## What changes under `R/`

Nothing. No file under `R/`, `inst/`, `src/`, `tests/` or `man/`, and neither `NAMESPACE` nor `DESCRIPTION`, may change.

## Rules

1. **Verify from the current source.** Before each block, read the code it exercises. Where you state an expected behaviour (Block E), derive it from the source and write it down before running.
2. **Use only the installed build** `~/R/fs-mr-dev/44a7c2c40f02`, read-only.
3. **Findings do not stop the campaign.** A check that fails is a finding.
   - Record its inputs, the check, and the error or difference.
   - Save a standalone reproducer script for each distinct kind of finding.
   - Carry on with the remaining analyses.
4. **Two exceptions:**
   - **A block stops early** if more than 10% of its analyses produce findings. The other blocks still run.
   - **The whole task stops** on an infrastructure failure: the library is missing or has the wrong commit, the disk is full, workers cannot start.
5. **Time cap: 8.5 hours of wall-clock after Phase 0.** At the cap, launch no new analyses, let running ones finish, and write the report with what completed.
6. Save results incrementally, so a stop loses nothing that finished.
7. Commit locally; **never push**. Save the report in the new folder **and copy it to `~/Downloads`**. Change nothing in fs-post-selection; its pool files may be read.

## Phase 0: preconditions

1. Confirm that `pwd` and `git rev-parse --show-toplevel` are both `/home/larryleon/Documents/GitHub/forestsearch`, on branch `experimental/mr-development`. Record HEAD.
2. Confirm that `git status --porcelain --untracked-files=no` is empty.
3. Confirm that `~/R/fs-mr-dev/44a7c2c40f02` exists and records `RemoteSha` `44a7c2c4…`.
4. Confirm that `git diff --quiet 44a7c2c4 HEAD -- R inst src NAMESPACE DESCRIPTION` succeeds: no package code has changed since the build's commit.
5. Copy this file into `dev/tasks/` and commit it alone.

**Gate G0:** if any of checks 1–4 fails, run nothing. Write `~/Downloads/STATUS_fs_forest_ci_stress_v03_not_started.md` saying which check failed, and stop.

## The checks applied to every analysis

| Check | Must hold |
|:--|:--|
| K1 runs | The route returns without error, or stops with a named refusal of an unsupported setting. Any other error is a finding |
| K2 native agreement | Assertions A and B pass. They are built into the route, so a mismatch error is a finding |
| K3 literal pipeline | The selector and the literal pipeline (as defined in the replay fix's Phase 3) pick the same candidate at zero perturbation and at every perturbed state checked |
| K4 availability | When the native search identifies a subgroup and calibration is run, all six procedures are available for both targets. Simultaneous and MR-simultaneous are computed through `fs_ff_simultaneous(result, star)`. Otherwise each unavailable row carries a reason; record it |
| K5 sanity | Every available interval has finite limits with lower ≤ estimate ≤ upper on the coefficient scale. Every available scale is positive |

Also record, per analysis:
- family size and native-status counts;
- the selected rule and its size;
- whether near-duplicate removal acted at any checked state, and whether it changed the winner;
- time per stage.

## Blocks

Run them in the order E, A, B, D, C. Every full-route analysis uses banks of **5,000 observed, 1,000 first-level and 500 inner** draws from fixed seeds.

### Block E: constructed edge cases (about 30 minutes)

For each case, write the expected behaviour from the source before running, then compare.

| Case | What |
|:--|:--|
| E1 | No candidate passes consistency: the route reports no selection cleanly |
| E2 | Exactly one candidate passes |
| E3 | A duplicated covariate column, giving identical memberships under different labels |
| E4 | Different memberships whose native near-duplicate keys coincide at some states, so the step acts |
| E5 | Exact ties in perturbed coefficients |
| E6 | Real-scale data with a candidate exactly at each boundary: size `n.min` and `n.min + 1`; events `d0.min − 1` and `d0.min` in each arm; `rmin` and `rmin + 1`; prevalence just below and at `minp` |
| E7 | Data forms: a covariate with missing values; covariates as factor, integer and logical; treatment as integer and as numeric; non-sequential and character IDs; rows sorted by time; duplicated IDs, which must give an error |
| E8 | Banks: minimum sizes (observed 2, outer 20, inner 2); row names in the wrong subject order, which must give an error; a non-finite entry, which must give an error |
| E9 | Every setting the route refuses, alone and in pairs: each gives an error that names it |
| E10 | Fit paths not yet exercised. (a) A family coordinate whose fit is non-finite: the route must stop with `mr_exp_forest_unreplayable`, not give an "unavailable" row. (b) A combination with native status 5, such as a survfit failure: the re-evaluation records its native status, and Assertion A still passes. Construct each if possible; if not, say why |
| E11 | A selected subgroup whose complement lacks events in one arm, if one can be constructed: record what the route does |
| E12 | The `N.x < 10` rule acting. It can act only when `n.min < 9`. Run settings with `n.min` below 9 on small constructed data, and on GBSG if the search completes, so the rule actually removes candidates. Check K2 and K3 |
| E13 | The `has_subgroups` gate and the inclusive consistency-stage re-filter changing the winner on real-scale data, not only on constructed tables. Block A's grid includes settings where they bind (`hr.consistency` above `hr.threshold`); report whether any of them changed a winner there |

### Block A: settings grid on the GBSG data (about 45 minutes)

Use the Table 4 forest data preparation and options from the proof-of-concept script, with `stop_threshold = NULL`, varying:

| Setting | Values |
|:--|:--|
| `n.min` | 40, 50, 60, 70, 80 |
| `d0.min` = `d1.min` | 5, 10, 15 |
| `hr.threshold` | 0.80, 0.90, 1.00, 1.25 |
| (`hr.consistency`, `pconsistency.threshold`) | (1.00, 0.90), (0.80, 0.90), (1.00, 0.80), (0.80, 0.70) |
| `maxk` | 1, 2 |

That is 480 configurations. Add:
- `maxk = 3` at the Table 4 values with each of the four threshold pairs: 4 configurations. If the route refuses `maxk = 3`, record the refusal;
- a finite `m1.threshold` at the 25th, 50th and 75th percentiles of the candidates' treated-arm medians, at Table 4 settings: 3 configurations;
- `er` and `pgr` with 20 cuts instead of 10, at Table 4 thresholds and at 0.90 / 0.80: 2 configurations.

For each configuration:
- run K1–K3, with the literal pipeline at zero and at 5,000 perturbed states;
- when a subgroup is identified, run the full route and apply K4 and K5.

### Block B: simulated trials across designs (about 3 hours)

| Factor | Levels |
|:--|:--|
| Pool | h10, h15 (existing pool files in fs-post-selection) |
| Trial size `n` | 250, 500, 1,000 |
| Censoring | `cens_adjust = log(1.5)` (baseline), and a heavier value that leaves roughly half the baseline events. Choose it from the source or a short pilot, and report it |
| Thresholds | 1 / 1 and 0.90 / 0.80 |
| Trials per cell | 100 |

That is 24 cells and 2,400 analyses.
- **Trial IDs:** 50001–50100 (h10) and 60001–60100 (h15), with data seed `2026120700L + id`.
- **`m1.threshold`:** in the n = 500 cells at 0.90 / 0.80, also run a second analysis of each trial with `m1.threshold` set to the median of that trial's candidates' treated-arm medians. This adds 200 analyses.
- **Banks:** built as in the proof of concept with seed `1026120700L + id`.
- **Generation and settings:** otherwise as in the replay fix's V1–V4.
- **Checks:** K1–K5, with the literal pipeline at zero and at 1,000 perturbed states.
- **Sizing rule:** run the first 10 trials of every cell first, and project Block B's total from them. If the projection exceeds 3.5 hours, run 50 trials per cell instead of 100 (and the `m1.threshold` extra on those 50), and report the projection and the change.

### Block D: invariance and reproducibility (about 45 minutes)

Use 30 identified trials: n = 500, thresholds 0.90 / 0.80, 15 per pool, taken from Block B.

| Check | Must hold |
|:--|:--|
| D1 repeat | The same call twice gives `identical()` results, except fields that record process IDs or timings |
| D2 workers | Calibration with 1, 8 and 30 workers gives `identical()` results, with the same exceptions |
| D3 row order | Three random row permutations of the data, with every bank's rows permuted to the same subject order. The selected membership is identical. Every estimate and limit agrees to 1e-8 relative. Report the largest difference |

### Block C: large agreement run (about 1 hour; runs last)

- **Design:** h10 and h15 at n = 500, both threshold pairs, 1,250 trials per cell: 5,000 analyses.
- **Trial IDs:** 70001–71250 (h10) and 80001–81250 (h15).
- **Scope:** family and assertion stage only, without calibration.
- **Checks:** K1–K3, with the literal pipeline at zero and at 1,000 perturbed states.

## Compute

Estimates from the GBSG production run at n = 500, 60 workers and 500 inner draws: 212 s per identified trial and 30 s per trial without a subgroup (about the cost of the family stage). Larger trials cost more.

| Block | Analyses | Workers | Expected wall-clock |
|:--|--:|:--|:--|
| E | About 70 | 1–8 | 30 minutes |
| A | 489 (full route on the identified ones) | Up to 60 | 45 minutes |
| B | 2,600 (full route), or 1,300 under the sizing rule | Up to 60 | About 3 hours |
| D | About 240 runs | Up to 30 | 45 minutes |
| C | 5,000 (family stage) | Up to 60 | 1 hour |
| **Total** | | | **About 6 hours, within the 8.5-hour cap** |

Report the actual wall-clock of each block.

## Phase 2: report and commit

1. Write `REPORT_fs_forest_ci_stress_v01.md` in `development_experimental/forest_ci_stress_2026-12-08/`, containing:
   - **Outcome first,** one table with one row per block: analyses planned, completed, with findings, and stopped early (yes or no), plus the wall-clock.
   - **Findings.** One row per distinct kind: block, check, inputs, what happened, how many analyses showed it, and the path of its reproducer. If there are none, say so.
   - **Block E:** each case with its expected behaviour, what happened, and PASS or FINDING.
   - **Blocks A and B, by setting or cell:**
     - identification rate;
     - family sizes (median and range);
     - K4 availability;
     - states at which near-duplicate removal acted, and at which it changed the winner;
     - literal-pipeline disagreements.
   - **Block B's sizing:** the projection, and whether the sizing rule applied.
   - **Block D:** the largest differences for D1–D3.
   - **Timings** per call, by trial size.
   - **A short plain-language reading,** then **anything not covered.**
2. **Copy the report to `~/Downloads/REPORT_fs_forest_ci_stress_v01.md`.**
3. Commit the scripts, summary tables, reproducers and report locally. Per-analysis raw outputs stay uncommitted in the folder if they exceed 100 MB in total; list them. Do not push.

## Dispositions

**Authorized:**
- the `dev/tasks/` copy;
- the new folder `development_experimental/forest_ci_stress_2026-12-08/`, with its scripts, outputs, reproducers and report;
- Blocks E, A, B, D and C at up to 60 workers, within the 8.5-hour cap, with Block B's sizing rule;
- using `~/R/fs-mr-dev/44a7c2c40f02` read-only;
- reading the fs-post-selection pool files;
- local commits;
- copying the report, or the not-started note, to `~/Downloads`.

**Not authorized:**
- any change to package code, tests, documentation, `NAMESPACE` or `DESCRIPTION`;
- fixing anything found;
- building new pools;
- installing into, changing or deleting anything under `~/R/fs-mr-dev/`;
- editing `CLAUDE.md`, `AGENTS.md`, or existing files under `dev/` or `development_experimental/`;
- changes in fs-post-selection;
- any simulation beyond these blocks;
- pushing.
