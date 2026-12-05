"""Build the editable v02 report and full-precision comparison from saved outputs."""
import argparse
import csv
import io
import math
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
APP = HERE.parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(APP))
from report import METHODS, NATIVE, PREVIOUS, TARGETS, fmt, fresh_records, interval, limits, publish, read_csv, table

BASENAME = "REPORT_GBSG_three_methods_70workers_v02"
REPAIR = """The saved forest error was reproduced with the original installation and the v02 prepared forest fit used solely for diagnosis. Seventy deterministic parent columns and two shared inner columns reached the original adapter. Its call to `mr_exp_calibration_bank()` entered `setup_parallel_SGcons()` and attempted to start the multisession pool. While fingerprinting the newly constructed 70-node PSOCK cluster, `future` called `uuid(cl)`, then `md5sum(bytes=serialize(x, connection=NULL))`. The serialized input was 2,500,903,600 bytes. This exceeded the 2,147,483,647-element integer-length limit in that hashing path. The captured stack ended before a parent calculation began. The error handler recorded zero accompanying warnings.

Each PSOCK node carried the launch call stack in its `calls` attribute. The calibration entry points had used `do.call()` with fitted inputs, large matrices and a function, embedding their values directly in those calls. Recording that stack on 70 nodes amplified the serialized object. Replacing those invocations with ordinary named-argument calls keeps the inputs bound to symbols on the stack. The package learner and checkout forest paths retain the same selector, numerical arguments and doFuture backend. A small check of the repaired boundary returned all 70 parent rows. Its one-parent tasks reused workers, so a probe assertion expecting 70 distinct PIDs failed. In the full application, the initialized pool and the PIDs attached to completed parents are recorded separately. The complete fresh run below used the original data and the declared production banks. The original condition call, compact stack and probe outcome are saved under `repaired/diagnosis/`."""
REPRODUCTION = """The standalone application is `run.R` with `design.R`, `fresh_forest.R` and `adapter/`. The repaired run and the v01 attempt have separate output trees. From the repository root, the first block renders the saved QMD with execution disabled. The second block installs the experimental package and runs fresh inference to unused output directories. Full fitted results from the reported run are retained locally in `dev/scratch/gbsg_70workers_repair/native/`.

```sh
D=development_experimental/learner_ci_2026-12-03/gbsg_70workers
quarto render "$D/REPORT_GBSG_three_methods_70workers_v02.qmd" --to pdf --no-execute
```

```sh
export GBSG_FORESTSEARCH_LIB=dev/scratch/gbsg_70workers_repair/lib
mkdir -p "$GBSG_FORESTSEARCH_LIB"
R CMD INSTALL --library="$GBSG_FORESTSEARCH_LIB" .
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
Rscript --vanilla "$D/run.R" "$D/reproduction/results" "$D/reproduction/native"
```

The read-only `repaired/verify_results.R` checks saved native estimates, memberships, interval availability and actual dispatch. `repaired/report.py` reads the saved CSVs to make this QMD and the full-precision comparison."""


def check_dispatch(folder, run):
    if not (folder / "dispatch.csv").exists():
        return None
    records = read_csv(folder / "dispatch.csv")
    if not records:
        return None
    parents = [int(row["parent"]) for row in records]
    counts = Counter(int(row["pid"]) for row in records)
    if parents != list(range(1, len(records) + 1)) or len(records) != int(run["parents"]):
        raise ValueError(f"Parent identity/count mismatch in {folder}")
    actual = len(counts), min(counts.values()), max(counts.values())
    recorded = tuple(int(run[key]) for key in ("workers", "min_parents", "max_parents"))
    if int(run["coordinator_pid"]) in counts or actual != recorded:
        raise ValueError(f"Worker assignment mismatch in {folder}")
    return actual


def maximum_limit_change(current, prior, learner):
    changes = [(abs(r[end] - prior[key][end]), key[1], key[2], end)
               for key, r in current.items() if key[0] == learner and r["available"] and prior[key]["available"]
               for end in ("lower", "upper")]
    if not changes:
        return "—"
    maximum, target, method, limit = max(changes)
    return f"{fmt(maximum)} ({target}, {method}, {limit})" if maximum >= 1e-11 else "<0.00000000001"


def write_report(result_dir):
    current, arms, runs = fresh_records(result_dir)
    # Comparison inputs enter only after all three fresh method records have loaded.
    v01, _, v01_runs = fresh_records(APP / "results")
    reference_rows = read_csv(PREVIOUS)
    prior = {(r["learner"], r["target"], r["method"]): interval(r, old=True) for r in reference_rows}
    prior_rules = {r["learner"]: r["selected_rule"] for r in reference_rows}
    if len(prior) != 24 or set(current) != set(prior) or set(current) != set(v01):
        raise ValueError("Each application must represent 24 target/interval combinations.")

    ci_rows, arm_rows, rule_rows, resource_rows, root_rows, differences = [], [], [], [], [], []
    warning_rows = []
    missing = []
    for tag, label in METHODS.items():
        folder = result_dir / tag
        run = runs[label]
        dispatch = check_dispatch(folder, run)
        elapsed = float(run["elapsed_seconds"])
        resource_rows.append([label, run.get("candidate_rows") or "—",
                              " / ".join(run.get(k) or "—" for k in ("observed", "parents", "inner")),
                              run.get("pool_size") or "—", dispatch[0] if dispatch else "—",
                              f"{dispatch[1]}–{dispatch[2]}" if dispatch else "—", f"{elapsed:.3f}"])
        if dispatch is None:
            missing.append(f"{label} returned no verifiable parent assignments.")
        elif int(run["pool_size"]) != 70 or [int(run[k]) for k in ("observed", "parents", "inner")] != [5000, 1000, 500]:
            missing.append(f"{label} has a different realized pool or bank size from the request.")
        warnings = read_csv(folder / "warnings.csv")
        for w in warnings:
            warning_rows.append((label, int(w["occurrences"]), " ".join(w["message"].split())))
        rule_rows.append(f"- *{label}* selected `{run['selected_rule']}`." if run["selected_rule"]
                         else f"- *{label}* returned no selected identity. {run.get('failure', '')}")
        rows = read_csv(folder / "intervals.csv") if (folder / "intervals.csv").exists() else []
        roots = {(r["target"], NATIVE[r["method"]]): r.get("usable_roots") or "—" for r in rows}
        for target, title in zip(TARGETS, ("Subgroup", "Complement")):
            ordinary, mr, calibrated, ij = (current[label, target, method] for method in NATIVE.values())
            ci_rows.append([label, title, f"{fmt(ordinary['estimate'])} ({limits(ordinary)})", fmt(mr["estimate"]),
                            limits(mr), limits(calibrated), limits(ij)])
            arm0, arm1 = (arms[label, target, a] for a in (0, 1))
            arm_rows.append([label, title, "—", "—", "—"] if arm0 is None else
                            [label, title, f"{arm0[0]} ({arm0[1]})", f"{arm1[0]} ({arm1[1]})",
                             f"{arm0[0]+arm1[0]} ({arm0[1]+arm1[1]})"])
            suffix = "sub" if target == "selected" else "comp"
            root_rows.append([label, title, run.get("native_usable_" + suffix) or "—",
                              roots.get((target, "calibrated ordinary"), "—"),
                              roots.get((target, "calibrated IJ"), "—")])
        differences.append([label, maximum_limit_change(current, v01, label),
                            maximum_limit_change(current, prior, label)])
    for (label, target, method), r in current.items():
        if not r["available"]:
            missing.append(f"{label} {target}, {method}. {r['reason']}")

    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    fields = ["estimate", "lower", "upper", "available", "reason"]
    writer.writerow(["learner", "target", "method", "current_rule", "v01_rule", "historical_rule"] +
                    [p + "_" + f for p in ("current", "v01", "historical") for f in fields])
    for key, value in current.items():
        label = key[0]
        writer.writerow([*key, runs[label]["selected_rule"], v01_runs[label]["selected_rule"], prior_rules[label]] +
                        [record[f] for record in (value, v01[key], prior[key]) for f in fields])
    publish(result_dir / "comparison.csv", buf.getvalue())
    available = sum(x["available"] for x in current.values())
    earlier_available = sum(x["available"] for x in v01.values())
    if missing:
        completion = "The application is incomplete. " + " ".join(missing)
    else:
        completion = "Every method returned all four interval constructions for the selected subgroup and its complement."
    rules_match = all(runs[label]["selected_rule"] == prior_rules[label] for label in runs)
    old_dina_grf_match = all(runs[label]["selected_rule"] == v01_runs[label]["selected_rule"] for label in ("DINA", "GRF"))
    ci_at_one = {method: [current[label,target,method]["lower"] <= 1 <= current[label,target,method]["upper"]
                          for label in runs for target in TARGETS] for method in ("MR-IJ normal", "calibrated ordinary")}
    interpretation = ""
    if available == 24 and all(ci_at_one["MR-IJ normal"]) and ci_at_one["calibrated ordinary"] == [True, False] * 3:
        interpretation = ("Each calibrated ordinary interval included HR 1 in the selected subgroup and lay below 1 "
                          "in its complement. All six MR-IJ normal intervals included 1.")
    col = ["Identifier", "Target"]
    warning_summary = "The application warning files contain no entries."
    if warning_rows:
        counts = Counter()
        for label, n, message in warning_rows:
            counts[label] += n
        totals = ", ".join(f"{label} {counts[label]:,}" for label in runs)
        common = Counter()
        for _, n, message in warning_rows:
            common[message] += n
        top, _ = common.most_common(1)[0]
        warning_summary = (f"The fresh application recorded warning counts of {totals}. "
                           f"The most frequent message was “{top}”. Per-method warning tables retain every message and count.")
    text = f"""---
title: "Hormonal therapy and recurrence-free survival in GBSG"
subtitle: "Three fresh analyses with 70-worker calibration · v02"
format:
  pdf:
    documentclass: article
    pdf-engine: pdflatex
    papersize: letter
    geometry: [left=0.65in, right=0.65in, top=0.63in, bottom=0.63in]
    fontsize: 10pt
    latex-auto-install: false
execute:
  enabled: false
---

## Selected subgroups and induced complements

{chr(10).join(rule_rows)}

Estrogen receptor (`er`) and progesterone receptor (`pgr`) are measured in fmol/l and tumour size in mm. Each complement contains the remaining subjects for that identifier. Counts give subjects (recurrences or deaths).

{table(col + ["No therapy", "Hormonal therapy", "Both arms"], arm_rows)}

## Hazard ratios and two-sided 95% intervals

{available} of 24 requested intervals were available. {completion} The hazard ratio compares hormonal therapy with no hormonal therapy. The three adjusted intervals in each row share the two-term MR point estimate.

{table(col + ["Unadjusted HR (CI)", "MR HR", "MR-IJ normal CI", "Calibrated ordinary CI", "Calibrated IJ CI"], ci_rows)}

{interpretation} Each result concerns the subgroup chosen by its own identifier or its induced complement. Separate target-specific intervals do not establish a treatment-by-subgroup interaction.

\\newpage

## The execution failure and repair

{REPAIR}

## Executed banks and worker assignments

Each method started from the original cohort and requested 5,000 observed Gaussian MR draws, 1,000 calibration parents and one 500-draw inner bank shared across parents. Seed 8316951 applied throughout. The three methods ran one at a time with one numerical-library thread per calibration worker. The GRF fitting stage used the established two native threads. The wall times below cover fitting and inference through return, before output serialization.

{table(["Identifier", "MR rows", "Observed / parents / inner", "Pool size", "Distinct worker PIDs", "Parents per worker", "Elapsed (s)"], resource_rows)}

The coordinator retained each parent's original index. The recorded worker counts come from those parent assignments. Signed type-1 quantiles use each method and target's pooled usable roots.

{table(col + ["Usable observed MR / 5,000", "Calibrated ordinary roots / 1,000", "Calibrated IJ roots / 1,000"], root_rows)}

{warning_summary}

## Data and clinical analysis

All 686 subjects in `survival::gbsg` retained their original order. Follow-up in months was `rfstime / 30.4375`, with `status = 1` denoting recurrence or death. The source analysis treats hormonal therapy as randomized. Individual randomization status is masked in the distributed data. Each target used the treatment-only Cox model with Efron ties and `hormon = 0` as the reference. Estimation, studentization and limits use log HR. The tables exponentiate estimates and limits.

\\newpage

## Search and inference settings

Candidate variables in order were age, menopausal status, tumour size, grade 3, positive nodes, progesterone receptor and estrogen receptor. The native settings were minimum size 60, observed arm-specific event minima of 10, up to two conditions, HR threshold 1, receptor cut settings of 10 and forced cuts at 0. Early stopping and optional near-duplicate pruning were off. Forest search used maximal effect with consistency screening, the native resample consistency threshold of 0.90 with two-decimal rounding, and HR consistency threshold 1. DINA used clinical-effect ranking. GRF used clinical-effect frontier ranking with depth two and discovery floor zero.

Inference keeps each fitted identifier and its native realized MR family fixed. Forest search replays its native effect and consistency screen. Each complement follows the same selected identity. The original centered two-term IJ, finite-bank subtraction and fallbacks, target-specific usable draws, ordinary influence norm and signed type-1 quantiles are retained.

## Comparison with previous applications

The comparisons used saved numerical records after the new results were written. The v01 70-worker application returned {earlier_available} native intervals across DINA and GRF and no forest interval. {"DINA and GRF reproduced the v01 selected rules." if old_dina_grf_match else "The individual v01 and current rule labels are given in the comparison CSV."} The earlier completed three-method application reported calibrated intervals for all targets. {"The three current rule labels match that earlier application." if rules_match else "Rule differences with the earlier completed application are recorded in the comparison CSV."}

The table gives the largest absolute difference between available two-sided HR limits for each identifier. A dash means no comparable returned endpoints.

{table(["Identifier", "Versus v01 70-worker run", "Versus earlier complete application"], differences)}

The earlier complete forest run also used 5,000/1,000/500 draws. Its DINA and GRF intervals came from separate reporting streams and larger banks of 10,000/4,000/10,000. The full-precision comparison file retains both estimates and endpoints, interval availability, and the selected rule for all three records. The current application evaluates one fitted dataset with the declared banks.

## Reproduction

{REPRODUCTION}
"""
    publish(APP / f"{BASENAME}.qmd", text.rstrip() + "\n")
    print(f"{available}/24 available intervals. " + completion)
    print("Current call times:", [row[-1] for row in resource_rows])
    print("Maximum differences:", differences)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=HERE / "results")
    write_report(parser.parse_args().results)
