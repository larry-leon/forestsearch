# R-code preservation archive and static comparison

This archive preserves two separate snapshots of five R sources:

- `rcode_baseline/`: the versions from the verified clean `master` commit `ee6d47854a86a604992689471a72f95cff67e1b5`.
- `rcode_codex_unauthorized/`: byte-for-byte copies of five files supplied in `~/Downloads/R_Codex-FUCKUP/`.

The active package sources under `R/` were not modified. `audit/unauthorized_vs_baseline.patch` is the complete unified diff. `audit/file_integrity.csv` maps each baseline source, supplied file, and archived copy with SHA-256. `MANIFEST.sha256` covers every file in this archive except the manifest itself.

The report is a static source audit, not a validation of the copied code. It describes additions and apparent intent without executing, installing, or integrating the files. In particular, new retained score/ledger fields have no consumers in the active MR inference entry points found during the bounded search; no claim of completed multiplier re-entry or MR functionality is made.
