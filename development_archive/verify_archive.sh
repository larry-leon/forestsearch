#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c MANIFEST.sha256
source_dir=/home/larryleon/Downloads/R_Codex-FUCKUP
for f in dina.R dina_subgroup.R forestsearch_helpers.R forestsearch_main.R grf_main.R; do
  cmp "rcode_baseline/$f" "../R/$f"
  cmp "rcode_codex_unauthorized/$f" "$source_dir/$f"
done
