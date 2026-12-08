# STATUS: TASK_fs_exact_forest_replay_v02, stopped on request

Stopped Mon 7 Dec 2026 by Larry's instruction during Phase 2, while I was still reading source. No Phase 2 code had been written. After the stop, nothing was committed, reverted or deleted, and the working tree was left as it was.

## Repository state

- **Branch:** `experimental/mr-development`
- **HEAD:** `662df03f7c0f0964a8b67e15645fdcbf327f5e63`

| Commit | What |
|:--|:--|
| `662df03f` | Phase 1: remove `mr_exp_forestsearch_ci()` and move the fixed-family engine into `R/fs_ff_engine.R` |
| `814a82d7` | Task v02 copied into `dev/tasks/`, committed alone |
| `d3790480` | (base) POC script, outputs and report |

**`git status --porcelain`:**

```
?? development_experimental/exact_forest_replay_2026-12-07/
```

There are no tracked modifications. The one untracked folder holds the Gate G1 scripts and their evidence (`g1/`):
- `g1_identity.R` and `g1_1_identity.csv`;
- `g1_results.R`, `g1_2_results_compare.csv`, `g1_2_reference.log` and `g1_2_new.log`;
- `g1_3_verify_derivative.R`, `g1_3_verify_derivative.log` and `g1_3_verify_unedited.log`.

None of it is committed.

## Phase 0: complete

- G0 passed:
  - `pwd` and the toplevel were both the repository root;
  - `d7273caf` is an ancestor of HEAD;
  - the POC folder is committed;
  - the tree was clean;
  - the reference library `RemoteSha` is `d7273caf…`.
- The task was copied into `dev/tasks/` and committed alone as `814a82d7`.

## Phase 1: complete, committed as `662df03f`

| Step | Status |
|:--|:--|
| 1a Inventory | Done. The task's two tables matched. The two extra grep hits (`tests/testthat/test-declaration-c0.R` and `test-declaration-calibration.R`, both in v0.5.0) contain the English word "digest" in comments, not a removed name. No v0.5.0 file references a removed name. `digest` was used only by removed code. The 12 functions depend only on released code (`.fs_mr_se_from_ij`, `.fs_mr_ij_var`, `.fs_preserve_rng`, `setup_parallel_SGcons`) |
| 1b Move | Done. `R/fs_ff_engine.R` holds the 12 functions verbatim from `git show d7273caf:inst/mr-exp/…`, with only the permitted line changed. Removing `R/mr_exp_api_docs.R` dropped `importFrom(utils, getFromNamespace)`, which the moved bodies call unqualified. I restored it with an `@importFrom utils getFromNamespace` tag in `R/fs_ff_engine.R` (step 1b.4) |
| 1c Edit `R/fs_mr_fixed_family.R` | Done. `.fs_ff_engine()` was removed and the engine functions are called directly. The `mr_exp_calibration` branch of `fs_ff_simultaneous()` and its documentation were removed, and the header comment was updated |
| 1d Delete, regenerate, build | Done. All files in the "Remove" table were deleted, `digest` was dropped from `DESCRIPTION`, and roxygen regenerated `NAMESPACE` and man pages. No v0.5.0 man page changed. The package built and installed into a temporary library (`/tmp/claude-1000/s/930826455391/scratchpad/lib_p1`), loads, and has no compiled code |

**Build note.** `development_experimental/mr_exp/` holds five tracked symlinks into the deleted `inst/mr-exp/`. They now dangle, and `R CMD build` on the working tree fails while copying them. The directory is `.Rbuildignore`d, so I built from a copy of the tree without `.git` and `development_experimental/`; the tarball contents are the same. The symlinks were not edited (task rule 6).

## Gate G1: all items passed on the build of the Phase 1 commit

### G1.1 function identity: PASS

| Module (d7273caf) | Function | Formals identical | Body identical | Note |
|:--|:--|:--|:--|:--|
| mr_exp_mr_calibration | mr_exp_mr_calibration_validate_bank | TRUE | TRUE | |
| mr_exp_mr_calibration | mr_exp_mr_calibration_quantile | TRUE | TRUE | |
| mr_exp_blocked_calibration | mr_exp_block_ij | TRUE | TRUE | |
| mr_exp_blocked_calibration | mr_exp_replay_coordinates | TRUE | TRUE | |
| mr_exp_blocked_calibration | mr_exp_replay_select | TRUE | TRUE | |
| mr_exp_blocked_calibration | mr_exp_calibration_bank | TRUE | TRUE | |
| mr_exp_blocked_calibration | mr_exp_dispatch_calibration | TRUE | FALSE | One deparsed line differs: exactly the permitted line. Substituting it into the reference body gives an identical body |
| mr_exp_blocked_calibration | mr_exp_calibration_parents | TRUE | TRUE | |
| mr_exp_blocked_calibration | mr_exp_ordinary_roots | TRUE | TRUE | |
| mr_exp_blocked_calibration | mr_exp_ordinary_quantiles | TRUE | TRUE | |
| mr_exp_blocked_calibration | mr_exp_ordinary_limits | TRUE | TRUE | |
| mr_exp_forest_identifier | mr_exp_observed_replay_state | TRUE | TRUE | |

### G1.2 identical results: PASS

- **How it was run:** one script, in two R processes, with numerical libraries single-threaded. Each process's workers were confirmed to load the same build.
- **Coverage:**
  - all eight `fs_ff_*` functions;
  - a GBSG survival family of 159 candidates, one of them unavailable (a single treatment arm);
  - simulated continuous and binary families;
  - both selectors;
  - `include_complement` TRUE and FALSE;
  - banks of 2,000 / 200 / 200 draws;
  - calibration run sequentially and on two workers.
- **Result:** all five fixtures are `identical()` to the reference build, with no tolerance. The parallel calibration equals the sequential one in both builds.
- **Gap:** the parallel case ran with the max selector only, because on that fixture the threshold selector admits nothing at the observed state.

### G1.3 earlier checks: PASS, with C1 and C4 not applicable

- **Unedited run:** run from a scratch copy, so the committed `results/` files are not overwritten. It stops at line 17, `E <- environment(forestsearch::mr_exp_forestsearch_ci)`, before any check runs.
- **Not applicable:**
  - C1 calls `E$mr_exp_forest_fit` (line 80) and C4 calls `E$mr_exp_forest_layers` (line 148); both functions were removed.
  - C8 no longer applies, per the task.
- **Scratch derivative:** it drops only line 17, the C1 and C4 blocks and C8. Its 18 checks for C2, C3, C5, C6 and C7 all pass.

### G1.4 file scope: PASS

- `git diff --name-status v0.5.0 HEAD -- R src inst` shows no modified or deleted file.
- `NAMESPACE` and `DESCRIPTION` changed only by the removal lines:
  - the seven `mr_exp_*` S3 methods;
  - the four `mr_exp_*` exports;
  - `useDynLib`;
  - `digest`.

### G1.5 nothing left over: PASS

- No removed name appears under `R/`, `inst/`, `tests/`, `vignettes/`, `man/` or in `NAMESPACE`.
- `src/` is gone and there is no `useDynLib`.
- The package builds, installs and loads.

## Not started

- **Phase 2:** no files were written. I had begun reading `forestsearch()` formals and the `sg_focus` aliases.
- **Phases 3–5:** no tests, no `verify.R`, no new `~/R/fs-mr-dev/` library, and no report. Nothing was pushed.

## Phase 2 points noted before the stop

- `stop_threshold` defaults to `pconsistency.threshold`, not NULL, so a call must pass NULL explicitly.
- I planned to capture the consistency stage's inputs with the same scoped-copy technique, to judge settings on the values that stage actually receives.
- On the near-duplicate step, the native row order at that step is `(-HR, K)`, stable on enumeration order. Under it, the candidate with the larger perturbed coefficient comes first and is the one kept. The task's Phase 3 test 2 ("the earlier one is selected even when the later coefficient is larger") would need checking against the source before it is written.
