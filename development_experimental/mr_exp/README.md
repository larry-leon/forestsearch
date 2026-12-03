# Experimental MR code (not part of the installed package)

This folder contains isolated `mr_exp_` experimental functions. They are not sourced by forestsearch, are not exported or installed, and do not alter `R/`, `NAMESPACE`, `DESCRIPTION`, or the established CRAN MR implementation.

## Components

- `mr_exp_parallel.R`: deterministic ordered dataset mapping with serial and Linux fork execution.
- `mr_exp_core.R`, `mr_exp_glm_adapter.R`, `mr_exp_cox_adapter.R`, and `mr_exp_first_layer.R`: observed-data influence interfaces and first-layer helpers.
- `mr_exp_mr_calibration.R`: fixed two-candidate selection, subgroup and induced-complement joint influence covariance, the existing two-term MR/IJ construction, F1 calibration, and iterated prepivoting. It uses immediate-parent unadjusted target centering at each resampling level.

The bounded Cox tests are in `development_experimental/tests/test_mr_exp_mr_calibration.R`; the fitted-Cox pilot report and scripts are in `development_experimental/cox_mr_calibration_2026-12-03/`. The pilot is not a coverage theorem and does not extend the Gaussian OLS exact-t argument to Cox. No experimental function is a stable public API.
