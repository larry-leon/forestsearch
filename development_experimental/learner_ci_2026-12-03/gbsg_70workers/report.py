"""Build the static three-method report from completed, independently saved results."""
import argparse
import csv
import io
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
METHODS = {"forest": "Forest search", "DINA": "DINA", "GRF": "GRF"}
NATIVE = {
    "Naive unadjusted": "Unadjusted",
    "Original normal MR-IJ": "MR-IJ normal",
    "calibrated_ordinary": "calibrated ordinary",
    "calibrated_ij": "calibrated IJ",
}
TARGETS = ("selected", "complement")
BASENAME = "REPORT_GBSG_three_methods_70workers_v01"
PREVIOUS = HERE.parent / "gbsg_application_2026-12-04/forest_v02/fixed/three_intervals.csv"


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def number(cell):
    return math.nan if cell in ("", "NA", None) else float(cell)


def fmt(x):
    return f"{x:#.3g}".rstrip(".") if math.isfinite(x) else "—"


def limits(r):
    if not r["available"]:
        return "Unavailable"
    return f"{fmt(r['lower'])}–{fmt(r['upper'])}"


def table(header, rows):
    return "\n".join(
        "| " + " | ".join(map(str, row)) + " |"
        for row in [header, ["---"] * len(header), *rows]
    )


def publish(path, text):
    if path.exists():
        if path.read_text() != text:
            raise FileExistsError(f"Preserving the existing, different file {path}")
    else:
        with path.open("x") as stream:
            stream.write(text)


def interval(row, old=False):
    if old:
        estimate, lower, upper = (number(row[k]) for k in ("hr_estimate", "hr_lower", "hr_upper"))
    else:
        estimate, lower, upper = (
            math.exp(number(row[k])) for k in ("estimate", "lower_95_two_sided", "upper_95_two_sided")
        )
    available = row["available"].upper() == "TRUE"
    if available != (math.isfinite(lower) and math.isfinite(upper)):
        raise ValueError(f"Inconsistent two-sided availability in {row}")
    return dict(estimate=estimate, lower=lower, upper=upper, available=available, reason=row["reason"])


def fresh_records(result_dir):
    estimates, arms, runs = {}, {}, {}
    for tag, label in METHODS.items():
        folder = result_dir / tag
        failure = folder / "failure.csv"
        if failure.exists():
            error, = read_csv(failure)
            runs[label] = {k: "" for k in ("observed", "parents", "inner", "candidate_rows",
                                            "workers", "min_parents", "max_parents", "selected_rule")}
            runs[label].update(elapsed_seconds=error["elapsed_seconds"], failure=error["reason"])
            for target in TARGETS:
                for arm in (0, 1):
                    arms[label, target, arm] = None
                for method in NATIVE.values():
                    key = label, target, method
                    estimates[key] = dict(estimate=math.nan, lower=math.nan, upper=math.nan,
                                          available=False, reason=error["reason"])
            continue
        run, = read_csv(folder / "run.csv")
        runs[label] = run
        for row in read_csv(folder / "intervals.csv"):
            key = label, row["target"], NATIVE[row["method"]]
            if key in estimates:
                raise ValueError(f"Duplicate interval {key}")
            estimates[key] = interval(row)
        for row in read_csv(folder / "counts.csv"):
            key = label, row["target"], int(row["hormon"])
            if key in arms:
                raise ValueError(f"Duplicate arm {key}")
            arms[key] = int(row["subjects"]), int(row["events"])
    expected = {(label, t, method) for label in runs for t in TARGETS for method in NATIVE.values()}
    if expected != set(estimates) or len(arms) != 12:
        raise ValueError("Fresh three-method results are incomplete")
    return estimates, arms, runs


def make_report(result_dir, previous):
    current, arms, runs = fresh_records(result_dir)
    # Only after all three new outputs exist do we open the v02 numerical table.
    old_rows = read_csv(previous)
    old = {(r["learner"], r["target"], r["method"]): interval(r, old=True) for r in old_rows}
    if set(old) != set(current) or len(old_rows) != len(current):
        raise ValueError("The v02 reference and fresh interval keys differ")
    old_rules = {r["learner"]: r["selected_rule"] for r in old_rows}
    results, comparison, resources, membership = [], [], [], []
    rules = []
    for label, run in runs.items():
        failed = bool(run.get("failure"))
        actual_banks = "—" if failed else " / ".join(run[k] or "—" for k in ("observed", "parents", "inner"))
        allocation = "—" if not run["min_parents"] else f"{run['min_parents']}–{run['max_parents']}"
        resources.append([label, run["candidate_rows"] or "—", actual_banks, run["workers"] or "—",
                          allocation, f"{float(run['elapsed_seconds']):.3f}"])
        if failed:
            rules.append(f"- *{label}* stopped before a subgroup or complement was returned. "
                         f"R reported `{run['failure']}`.")
        else:
            rules.append(f"- *{label}* selected `{run['selected_rule']}`.")
        for target in TARGETS:
            u, mr, ordinary, ij = (current[label, target, m] for m in NATIVE.values())
            prev_mr, prev_ord = (old[label, target, m] for m in ("MR-IJ normal", "calibrated ordinary"))
            target_name = "Subgroup" if target == "selected" else "Complement"
            results.append([label, target_name, f"{fmt(u['estimate'])} ({limits(u)})" if u["available"] else "—",
                            fmt(mr["estimate"]), limits(mr) if mr["available"] else "—",
                            limits(ordinary) if ordinary["available"] else "—", limits(ij) if ij["available"] else "—"])
            comparison.append([label, target_name, fmt(prev_mr["estimate"]), fmt(mr["estimate"]),
                               limits(prev_mr), limits(mr) if mr["available"] else "—", limits(prev_ord)])
            arm0, arm1 = (arms[label, target, a] for a in (0, 1))
            membership.append([label, target_name, "—", "—", "—"] if failed else
                              [label, target_name, f"{arm0[0]} ({arm0[1]})",
                               f"{arm1[0]} ({arm1[1]})", f"{arm0[0]+arm1[0]} ({arm0[1]+arm1[1]})"])
    comparison_csv = io.StringIO()
    out = csv.writer(comparison_csv, lineterminator="\n")
    out.writerow(["identifier", "target", "interval", "v02_rule", "fresh_rule", "v02_hr", "fresh_hr",
                  "v02_lower", "fresh_lower", "v02_upper", "fresh_upper", "v02_available", "fresh_available",
                  "fresh_reason"])
    for key, a in current.items():
        o = old[key]
        out.writerow([*key, old_rules[key[0]], runs[key[0]]["selected_rule"],
                      o["estimate"], a["estimate"], o["lower"], a["lower"], o["upper"], a["upper"],
                      o["available"], a["available"], a["reason"]])
    publish(result_dir / "comparison_v02.csv", comparison_csv.getvalue())

    totals = [f"{label} {run['elapsed_seconds']} s" for label, run in runs.items()]
    differences = [f"- {label} v02 `{old_rules[label]}`, fresh `{r['selected_rule']}`."
                   for label, r in runs.items() if not r.get("failure") and r["selected_rule"] != old_rules[label]]
    rule_text = ("The identifiers that returned a subgroup selected the same rules as v02." if not differences else
                 "The rule text differed as follows.\n\n" + "\n".join(differences))
    if any(r.get("failure") for r in runs.values()):
        rule_text += " A dash marks an unreturned fresh result. The corresponding v02 values describe only the earlier application."
    available = sum(r["available"] for r in current.values())
    ci_shift = []
    for label in runs:
        pairs = []
        for key, r in current.items():
            if key[0] != label or not r["available"] or not old[key]["available"]:
                continue
            for end in ("lower", "upper"):
                pairs.append((abs(r[end] - old[key][end]), key[1], key[2], end, old[key][end], r[end]))
        if pairs:
            change, target, method, end, before, after = max(pairs)
            if change < 1e-11:
                ci_shift.append(f"All {label} limits agreed to within $10^{{-11}}$ HR units.")
            else:
                ci_shift.append(f"The largest {label} limit change was {fmt(change)} HR units "
                                f"({target} {method} {end} limit, {fmt(before)} to {fmt(after)}).")
    native_counts = [f"{label} had {int(run['native_usable_sub']):,} usable observed draws for its subgroup "
                     f"and {int(run['native_usable_comp']):,} for its complement."
                     for label, run in runs.items() if run.get("native_usable_sub")]
    text = f"""---
title: "Hormonal therapy and recurrence-free survival in GBSG"
subtitle: "Three fresh subgroup analyses requesting 70 calibration workers"
date: "2026-12-04"
format:
  pdf:
    documentclass: article
    pdf-engine: pdflatex
    papersize: letter
    geometry: [left=0.65in, right=0.65in, top=0.65in, bottom=0.65in]
    fontsize: 10pt
    latex-auto-install: false
execute:
  enabled: false
---

## Selected subgroups and induced complements

{chr(10).join(rules)}

Here `er` and `pgr` are estrogen and progesterone receptor concentrations in fmol/l, `size` is tumour size in mm and `grade3` indicates grade 3 disease. Each complement consists of the remaining subjects under that identifier.

{table(["Identifier", "Target", "No therapy, n (events)", "Hormonal therapy, n (events)", "Both arms, n (events)"], membership)}

## Hazard ratios and two-sided 95% intervals

The hazard ratio compares hormonal therapy with no hormonal therapy for recurrence or death. Of the 24 requested two-sided intervals, {available} were returned. DINA and GRF each returned unadjusted and MR-IJ normal results. Both calibrated methods returned the same R error as the forest attempt for both targets. Dashes indicate unavailable results. The error message alone does not identify its cause.

{table(["Identifier", "Target", "Unadjusted HR (CI)", "MR HR", "MR-IJ normal CI", "Calibrated ordinary CI", "Calibrated IJ CI"], results)}

All four available MR-IJ normal intervals include HR 1. Each interval concerns its own selected target. The single-cohort comparisons do not establish treatment-effect modification.

\\newpage

## Data and inference

Each fit starts from all 686 complete-prognostic-data subjects in `survival::gbsg`, preserving the original row order. Recurrence or death is an event (`status = 1`), and follow-up in months is `rfstime / 30.4375`. Hormonal therapy is coded 1 and no therapy 0. Individual randomization status is masked in the distributed data. Following the article, the application treats hormonal therapy as randomized. The treatment-only Cox model uses Efron ties. All MR and calibration calculations use log HR. The tables exponentiate the saved point estimates and bounds.

The ordered candidate covariates were age, menopausal status, tumour size, grade 3, positive nodes, progesterone receptor and estrogen receptor. Each analysis supplied minimum size 60, arm-specific event minima of 10, a maximum of two conditions, an HR threshold of 1, the established receptor cut settings of 10 and forced cutpoints at 0. Early stopping and optional near-duplicate pruning were off. Forest search used maximal effect with consistency screening, the closed-form `resample` convention, HR consistency threshold 1, and a consistency threshold of 0.90 with two-decimal rounding. DINA ranked by clinical effect. GRF used the clinical-effect-ranked frontier, depth two and discovery floor zero.

Inference keeps the fitted learner and realized candidate family fixed and replays clinical selection within that family. The forest adapter specifies native MR consistency admission for each perturbation. The requested CI definitions retain the native two-term MR, original centered two-term IJ, finite-bank corrections, fallbacks, ordinary influence-norm scale and signed type-1 quantiles.

## Fixed computation

All three methods requested 5,000 observed Gaussian MR draws, 1,000 calibration parents and one 500-draw inner bank shared by the parents, with seed 8316951. At launch 128 logical CPUs, 211 GiB available memory and 125 available R connections were recorded, with a one-minute load of 1.04. The methods ran sequentially. Each requested 70 multisession workers and one numerical-library thread per calibration worker. The native GRF training stage used two threads. Elapsed time runs from the start of each method to return or error, before saving. No method returned a calibration dispatch record. The actual worker counts, parent allocations, completed parent and inner draw counts and usable calibration roots therefore cannot be verified.

{table(["Identifier", "MR candidate rows", "Observed / parent / inner draws", "Workers used", "Parents per worker", "Elapsed (s)"], resources)}

{' '.join(native_counts)} Both learners reported the original IJ variance source for each target.

\\newpage

## Comparison with the previous application

All three fresh attempts had finished and their results or recorded errors had been saved before the v02 numerical table was read. {rule_text}

{table(["Identifier", "Target", "v02 MR HR", "Fresh MR HR", "v02 MR-IJ normal CI", "Fresh MR-IJ normal CI", "v02 calibrated ordinary CI"], comparison)}

The v02 report had calibrated intervals for all six targets. This application returned none. {' '.join(ci_shift)}

The previous forest analysis also used 5,000 observed, 1,000 parent and 500 inner draws. The historical DINA and GRF reporting chains used 10,000 observed, 4,000 parent and 10,000 inner draws each, with separately assigned reporting streams. Thus their MR centers and limits can differ even when the selected rule and ordinary Cox estimates agree. The saved comparison CSV gives both full-precision HR estimates and both pairs of limits for all 24 intervals. Numerical repeatability and coverage were outside this single-run application.

## Reproduction

The standalone source and its forest adapter are packaged beside this report. The new analysis reads the original cohort from the installed survival package. `design.R` defines the data preparation and fixed settings. This report reads the saved learner interval, count and run tables and the forest error record. Only the comparison step reads `gbsg_application_2026-12-04/forest_v02/fixed/three_intervals.csv` from the prior application.

From the repository root, render the saved report with the first two commands. The second block launches a fresh analysis and requires a new results directory.

```sh
D=development_experimental/learner_ci_2026-12-03/gbsg_70workers
quarto render "$D/REPORT_GBSG_three_methods_70workers_v01.qmd" --to pdf --no-execute
```

```sh
export GBSG_FORESTSEARCH_LIB=dev/scratch/parallel_ci_20261204/lib
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
Rscript --vanilla "$D/run.R" "$D/results-reproduction"
```
"""
    publish(HERE / f"{BASENAME}.qmd", "\n".join(line.rstrip() for line in text.splitlines()) + "\n")
    print(f"Saved comparison for {len(current)} intervals. " + ", ".join(totals))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=HERE / "results")
    parser.add_argument("--previous", type=Path, default=PREVIOUS)
    args = parser.parse_args()
    make_report(args.results, args.previous)
