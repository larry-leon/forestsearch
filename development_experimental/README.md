# Experimental MR development

This directory holds non-installed, experimental MR code, its focused tests, source-integrity checks, and the bounded Cox MR calibration pilot dated 2026-12-03. None of the code here is part of the installed forestsearch namespace or the legacy `R/` source tree.

## Current experimental components

- `mr_exp/`: seeded dataset mapping and experimental influence-based MR/IJ and first/second-layer calibration functions.
- `tests/`: source-integrity guard and targeted experimental tests.
- `cox_mr_calibration_2026-12-03/`: reproducible fixed-candidate Cox pilot, six-method paired comparison, compact results, and report. Raw per-trial checkpoint objects remain in the Downloads return folder and are not tracked.

Run the legacy-source guard from the repository root:

```sh
Rscript development_experimental/tests/test_source_integrity.R
```

The SHA-256 manifest records all files in `development_experimental/` except itself. The frozen 125-file `R/` baseline is recorded separately at `tests/legacy_R_SHA256_ee6d4785.txt`.
