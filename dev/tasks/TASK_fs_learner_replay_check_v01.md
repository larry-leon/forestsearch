# TASK: do the DINA and GRF routes replay their identifiers exactly? Read-only check (v01)

| | |
|:--|:--|
| Date | Tue 8 Dec 2026 |
| **Session must already be in** | **`/home/larryleon/Documents/GitHub/forestsearch`**. If it is not, stop and say so. Do not change directory or start another session |
| Repository | forestsearch, branch `experimental/mr-development` |
| forestsearch build | `~/R/fs-mr-dev/44a7c2c40f02` (commit `44a7c2c4`), read-only |
| Kind | **Read-only diagnosis.** No package code changes |
| Approved by | Larry, by sending this task's kickoff |

## Input

`~/Downloads/TASK_fs_learner_replay_check_v01.md` (this file).

## Another session may be using the machine

The GBSG production run may be running in fs-post-selection. Use **at most 8 workers** in this task. Do not touch fs-post-selection, except for reading the pool files named below.

## Why

The forest-search route's replay ranged over candidates the native search could never select. Its MR family skipped native criteria such as event minima and the strict size rule. Larry's standard is that the replay implements every criterion of the identifier's algorithm, or the setting is refused.

The DINA and GRF routes of `mr_exp_forestsearch_ci()` have not been checked against that standard. Table 4's DINA and GRF rows and Table S10 come from them.

**By design**, the manuscript holds discovery fixed during resampling:
- DINA's discovered family;
- GRF's frontier and its global discovery gate.

That is not under test. **What is under test** is everything after discovery: the clinical stage's candidate set, its admission criteria, its ranking and its ties. Does the replay apply exactly what the native identifier applies?

## Rules

1. **Verify from source.** Describe what the code does, with file and line, not what documentation says.
2. **No changes** to any file under `R/`, `inst/`, `src/`, `tests/` or `man/`, nor to `NAMESPACE` or `DESCRIPTION`. Use the installed build only. No `trace()` and nothing that alters the namespace; scoped copies, as in the forest-search proof of concept, are fine.
3. **A failed comparison is a finding, not a stop.** Record it and continue with the other cases, so the report characterizes each route fully. Stop only on an infrastructure failure: the library is missing, or the wrong build loads.
4. Commit locally; **never push**. Save the report in the new folder **and copy it to `~/Downloads`**.

## Phase 0: setup

1. Confirm that `pwd` and `git rev-parse --show-toplevel` are both `/home/larryleon/Documents/GitHub/forestsearch`.
2. Confirm that there are no tracked changes. Record the branch and HEAD.
3. Confirm that `~/R/fs-mr-dev/44a7c2c40f02` records `RemoteSha` `44a7c2c4…`.
4. Copy this file into `dev/tasks/` and commit it alone.

**Gate G0:** any check fails → stop.

## Phase 1: read the source (no runs)

For **DINA** and for **GRF** separately, write a table with one row per step of the native identifier, in order. For each step give:
- what the native code does, with file and line;
- how the MR replay handles it, with file and line. The replay includes the parts of `fs_mr_inference()` and its helpers that the route uses;
- a classification:
  - **exact**: replayed identically;
  - **fixed by design**: discovery, held at its observed outcome;
  - **omitted**: a native criterion the replay does not apply;
  - **different**: applied, but not identically, such as inclusive instead of strict, a different scale, or different tie handling.

Cover at least these steps:
1. **Discovery:** how DINA's family and GRF's frontier and gate are formed.
2. **Candidate set entering the clinical stage,** and where the replay's MR family is built. Say whether that construction is in released code (tag `v0.5.0`) or experimental code.
3. **Clinical admission criteria,** each one:
   - minimum size: strict or inclusive;
   - per-arm event minima;
   - prevalence or redundancy rules, if any;
   - the existence and fit checks;
   - the clinical effect floor: strict or inclusive, and on which scale;
   - any other screen.
4. **The full-cohort candidate** (DINA), whose complement is empty.
5. **Ranking and ties.**
6. **No identification:** when the native identifier returns no subgroup, and what the replay does then.

Settings are those of Table 4's DINA and GRF analyses, as written out in fs-post-selection's `manuscript_rev2/analyses/table4_gbsg_2026-12-08_v01/table4_gbsg_v01.qmd` (read-only). Note any criterion whose behaviour depends on a setting.

## Phase 2: checks on data

### Cases

| Case | Data | Identifiers |
|:--|:--|:--|
| L1 | `survival::gbsg`, prepared and analysed exactly as in the Table 4 `.qmd` | DINA, GRF |
| L2 | 10 trials from each GBSG pool (h10 and h15), IDs 20001–20010 and 10001–10010 as in forestsearch v03's verification. Same trial generation; Table 4's DINA and GRF settings | DINA, GRF |
| L3 | The continuous-outcome design of Section S7 (400 subjects, four strata): one dataset per gap (k = −1, 0, +1), with the generator and settings S7's results came from. If they cannot be found from source, say so and skip L3 | DINA, GRF |

Pools are at `/home/larryleon/Documents/GitHub/fs-post-selection/manuscript_rev2/analyses/gbsg_table3_S7_S9_2026-12-07_v01/results/pools/` (read-only).

### Comparisons for each case and identifier

| Check | What is compared |
|:--|:--|
| A family | The replay's MR family against the set of candidates the native clinical stage actually evaluated, by membership. Count extras in the replay and candidates missing from it, by the native criterion responsible |
| B zero perturbation | At the observed coefficients: the replay's selected candidate against the native winner, and the replay's admitted set against the native qualifying set |
| C perturbed states | At 1,000 perturbed states, `beta + crossprod(Psi, xi)` from a seeded Gaussian bank: the replay's selection against the **literal native clinical rule** applied to the perturbed clinical coefficients, with discovery held fixed. Count disagreements, and classify each by the step in Phase 1 responsible |
| D consequence | Where A or C shows a difference: the share of perturbed winners that fall outside the native clinical candidate set, as the forest-search proof of concept reported for forest search |

**The literal native clinical rule.** Apply the native code itself, as far as possible, to the perturbed clinical coefficients, with the observed discovery outcome held fixed. Where the native code cannot be called on a perturbed state, re-implement that one step from source, and quote the lines in the report.

## Phase 3: report and commit

1. Write `REPORT_fs_learner_replay_check_v01.md` in `development_experimental/learner_replay_check_2026-12-08/`, containing:
   - **Outcome first,** one table per identifier: cases × checks A–D, with counts.
   - **The Phase 1 step tables.**
   - **Every "omitted" or "different" step:** its effect on A–D, and whether the code responsible is released or experimental.
   - **A short plain-language reading:** does each route meet the standard, and if not, what would have to change.
   - **What could not be checked, and why.**
2. **Copy the report to `~/Downloads/REPORT_fs_learner_replay_check_v01.md`.**
3. Commit the folder (scripts, outputs, report) locally. Do not push.

## Compute

| Case | Analyses |
|:--|:--|
| L1 | 2 |
| L2 | 40 |
| L3 | 6 |

Each analysis uses 1,000 perturbed states, with at most 8 workers. Report the wall-clock; it should be under an hour.

## Dispositions

**Authorized:**
- the `dev/tasks/` copy;
- the new folder with its scripts, outputs and report;
- reading forestsearch source, the Table 4 `.qmd` and the pool files;
- the runs above at up to 8 workers, using the installed build;
- local commits;
- copying the report to `~/Downloads`.

**Not authorized:**
- any change to package code, tests, documentation, `NAMESPACE` or `DESCRIPTION`;
- fixing anything found;
- any change in fs-post-selection, or under `~/R/fs-mr-dev/`;
- more than 8 workers;
- pushing.
