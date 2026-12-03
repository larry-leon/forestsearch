# Experimental MR architecture (interfaces only)

This directory is an isolated design scaffold. Its functions deliberately stop with an explicit “not implemented” error. They are not sourced by the package, are not installed, and do not change `R/`, `NAMESPACE`, `DESCRIPTION`, or the existing MR implementation.

## Proposed data flow

1. `mr_exp_prepare()` accepts observed data, a fixed candidate family, an adapter, and a prespecified selection/admission map. It should return candidate estimates and a subject-aligned matrix of estimated influence contributions. The estimated joint covariance is `crossprod(Psi)` under the package's contribution normalization. It must contain no DGM truths or oracle covariance.
2. `mr_exp_glm_adapter()` and `mr_exp_cox_adapter()` fit each candidate-specific reporting model and return the coefficient and its subject-level influence contribution keyed to immutable subject IDs. The Cox contract defaults to Efron ties and `timefix = TRUE`; model-specific estimands and treatment-benefit orientation must be supplied explicitly.
3. The MR layer reuses the established two-term correction and the original IJ functional. That layer estimates a point correction and IJ scale from observed-data influence contributions plus a first multiplier bank.
4. A distinct distributional layer estimates the reference law. `mr_exp_nested_studentize()` describes the existing nested reference construction; `mr_exp_iterated_prepivot()` describes an additional bootstrap/prepivot calibration. Neither is equivalent to the current `ci_method = "field"` option.
5. `mr_exp_map_datasets()` is only a generic, reproducibly seeded task map. It has no statistical role and launches no workers in this scaffold.

## Iterated-statistic contract

Let the observed selected target be `beta_{H(D)}` and the retained two-term estimate be `beta_tilde_MR(D)`, with the original IJ scale `s_IJ(D)`. The root statistic is

```text
T_MR(D) = {beta_tilde_MR(D) - beta_{H(D)}} / s_IJ(D).
```

The first-level multiplier sample perturbs the estimated joint influence vector and reapplies the complete selection map, producing `D*`, selected identity `H(D*)`, an unadjusted reference coefficient `beta_hat^*_{H(D*)}`, a two-term estimate `beta_tilde_MR(D*)`, and IJ scale `s_IJ(D*)`. A nested-MR statistic must state its centering and scale explicitly. A genuine iterated/prepivoted construction additionally uses a conditional second-level law, centered at the level-one reference target for the level-one selected identity, not at the original data's selected identity by default. The calibrated statistic is a conditional tail probability (or its monotone transform) computed from that second-level law; the outer quantile is then inverted for the target parameter. Exact centering, selection re-entry, and whether the second-level MR correction is recomputed are design decisions requiring a separately authorized implementation specification.

A first-level MR-centered construction is conceivable only if the conditional target and statistic are redefined consistently. It does not follow automatically from Beran's prepivoting framework. Near local ties, selection is non-smooth; iterating a bootstrap does not itself establish pointwise validity, uniform validity, or higher-order refinement. These are unresolved theoretical claims, not results of this architecture audit.

The original two-term MR point correction and IJ covariance functional are retained as compatibility requirements. The ordinary model SE for the selected fit is a distinct quantity. In the existing source, `.fs_mr_se_from_ij()` may fall back from corrected IJ to raw IJ and then Wald; the proposed iterated calibration must not silently relabel or replace those existing procedures.

## Intended dependencies and boundaries

The current MR code already dispatches through `.fs_mr_pieces()` to `.consistency_cox_pieces()` and `.consistency_glm_pieces()`, assembles candidate influences in `.fs_mr_assemble()`, reapplies ranking/admission through `.fs_mr_select()`, and calculates IJ variance through `.fs_mr_ij_var()`. Candidate family construction and focus mapping live in `.fs_mr_family_from_table()` and `.fs_mr_reselection_from_focus()`. These are internal helpers, so their contracts are not stable public APIs.

Existing parallel infrastructure includes `future`, `future.apply`, `foreach`, and `doFuture`; a new wrapper should use deterministic per-task streams and restore caller RNG/plan state. No dependency changes are proposed. The only executable artifact in `tests/` checks source hashes and naming isolation; it does not test inference.
