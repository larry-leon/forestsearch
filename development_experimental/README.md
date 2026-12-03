# Non-invasive experimental MR architecture audit

This folder contains a proposed interface map, nonfunctional `mr_exp_` stubs, and a source-integrity/name-isolation check. Nothing here is sourced by forestsearch. No package source, namespace, dependency metadata, manuscript, simulation, or inference result was changed.

Run the read-only guard from the repository root:

```sh
Rscript development_experimental/tests/test_source_integrity.R
```

The SHA-256 manifest records all `R/` sources at baseline commit `ee6d47854a86a604992689471a72f95cff67e1b5`. New experimental R sources are excluded only by an explicit narrow name/path allowlist in the guard.

`MANIFEST.sha256` records the SHA-256 hashes of all files in this folder except the manifest itself. `tests/legacy_R_SHA256_ee6d4785.txt` separately records the frozen package-source baseline.
