"""Build the execution-disabled Quarto report from completed result files."""
import csv
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
REPORT = HERE / "REPORT_three_method_installed_CI_API_v01.qmd"
METHODS = {"forest": "Forest search", "DINA": "DINA", "GRF": "GRF"}
TARGETS = {"selected": "Subgroup", "complement": "Complement"}
INTERVALS = ("Naive unadjusted", "Original normal MR-IJ", "calibrated_ordinary", "calibrated_ij")


def read(filename):
    with filename.open(newline="") as stream:
        return list(csv.DictReader(stream))


def table(headers, rows):
    return "\n".join("| " + " | ".join(map(str, row)) + " |"
                     for row in [headers, ["---"] * len(headers), *rows])


def hr(row, field):
    return f"{math.exp(float(row[field])):#.3g}".rstrip(".")


def limits(row):
    return hr(row, "lower_95_two_sided") + "–" + hr(row, "upper_95_two_sided")


def make_report():
    intervals, rules, dispatch, comparison = [], [], [], []
    old = read(OUT / "comparison_v02.csv")  # written by verify.R after all fresh fits are saved
    if len(old) != 24:
        raise ValueError("A completed per-interval comparison is required.")
    for tag, label in METHODS.items():
        folder = OUT / tag
        run, = read(folder / "run.csv")
        rows = read(folder / "intervals.csv")
        by_target = {(r["target"], r["method"]): r for r in rows}
        if len(rows) != 8 or not all(r["available"] == "TRUE" for r in rows):
            raise ValueError(f"Incomplete installed application for {label}")
        rules.append(f"- {label} selected `{run['selected_rule']}`.")
        arms = read(folder / "counts.csv")
        for target, title in TARGETS.items():
            raw, mr, ordinary, ij = (by_target[target, method] for method in INTERVALS)
            subjects = sum(int(r["subjects"]) for r in arms if r["target"] == target)
            events = sum(int(r["events"]) for r in arms if r["target"] == target)
            intervals.append([label, title, f"{subjects} ({events})", f"{hr(raw, 'estimate')} ({limits(raw)})",
                              hr(mr, "estimate"), limits(mr), limits(ordinary), limits(ij)])
        # The saved indexed dispatch ledger records work assignments independently of pool size.
        assignments = read(folder / "dispatch.csv")
        workers = len({r["pid"] for r in assignments})
        if workers != int(run["workers"]) or len(assignments) != int(run["parents"]):
            raise ValueError(f"Inconsistent dispatch ledger for {label}")
        selected = by_target["selected", "calibrated_ordinary"]
        comp = by_target["complement", "calibrated_ordinary"]
        dispatch.append([label, run["candidate_rows"], run["pool_size"], workers,
                         f"{run['min_parents']}–{run['max_parents']}",
                         run["elapsed_seconds"], f"{run['native_usable_sub']} / {run['native_usable_comp']}",
                         f"{selected['usable_roots']} / {comp['usable_roots']}"])
        reasons = sorted({r["root_status"] for r in read(folder / "parent_counts.csv")
                          if r["root_status"] != "finite root" and int(r["Freq"]) > 0})
        pair = [r for r in old if r["identifier"] == tag]
        delta = max(abs(float(r[k]) - float(r["v02_" + k]))
                    for r in pair for k in ("estimate_hr", "lower_hr", "upper_hr"))
        identity = all(r[k] == "TRUE" for r in pair for k in ("same_rule", "same_membership", "same_ordered_family"))
        comparison.append([label, "Yes" if identity else "See comparison CSV", f"{delta:.3g}",
                           ", ".join(reasons) if reasons else "All roots finite"])

    clinical = table(["Identifier", "Target", "Subjects (events)", "Unadjusted HR (CI)", "MR HR",
                      "MR-IJ normal CI", "Calibrated ordinary CI", "Calibrated IJ CI"], intervals)
    timing = table(["Identifier", "MR rows", "Pool", "Active PIDs", "Parents per active PID", "Time (s)",
                    "Usable observed S / C", "Usable roots S / C"], dispatch)
    comparisons = table(["Identifier", "Same rule, subjects and family order", "Largest HR difference",
                         "Missing-root reason"], comparison)
    text = """---
title: "Three identifiers through the installed forestsearch CI interface"
subtitle: "Fixed-draw GBSG application · v01"
format:
  pdf:
    pdf-engine: pdflatex
    geometry: [left=0.62in, right=0.62in, top=0.6in, bottom=0.65in]
    fontsize: 10pt
    papersize: letter
    latex-auto-install: false
execute:
  enabled: false
---

## Three fresh fits on the same cohort

The installed `forestsearch::mr_exp_forestsearch_ci()` returned all 24 requested two-sided 95% intervals. Each identifier ran once from `survival::gbsg`. All 686 subjects contributed, with 299 recurrences or deaths. The treatment-only Cox model compares hormonal therapy to no hormonal therapy. The article's analysis treats assignment as randomized, with individual randomization status masked in the distributed data. Follow-up is measured in months.

RULES

The receptor variables `er` and `pgr` denote estrogen and progesterone receptor concentrations. Size is measured in mm and `grade3` indicates grade 3. Each complement contains all other subjects relative to that method's selected rule.

CLINICAL

Estimates and limits are exponentiated from log HR. The three adjusted intervals share the two-term MR estimate. Results describe each method's own subgroup and complement. The intervals have target-specific interpretation. One application cannot establish treatment-effect modification or measure coverage. Per-arm subject and event counts, full working-scale estimates, availability and one-sided bounds are in the saved per-method records.

\\newpage

## What the installed method computes

Forest search uses `subgroup_method="consistency"`, `sg_focus="maxeffCons"`, native resample consistency and Gaussian two-term MR-IJ with complement inference for Cox HR data. This public forest path requires new data. Historical forest fits omit the native MR preparation. Existing supported DINA and GRF new-data and saved-fit options continue to use the same interface.

During a fresh search, call-local bindings retain the ordered, fitted candidate rows, subject influences and selected identity used by native MR. The adapter checks the native admission floors and zero-perturbation winner. Every observed winner's native complement fit is retained, including failed fits. The native clinical assembler supplies the remaining complement columns needed by calibration. The compiled scan ships in the package. Each multisession process resolves its own registered routine and evaluates the inclusive floors in original row order, retaining the first maximum. Named calls pass the fitted inputs and banks to the shared engine.

The observed search uses minimum size 60, at least 10 events in each arm and at most two conditions from age, menopausal status, size, grade 3, nodes, progesterone receptor and estrogen receptor. Forest consistency uses HR thresholds of 1 and Pcons 0.90 with two-decimal rounding. Section 9B of native MR reconstructs its size-qualified family, without reapplying the observed per-arm event minima. The installed path preserves that distinction and native duplicate handling. DINA uses clinical-effect ranking. GRF uses clinical-effect frontier ranking. Inference keeps the fitted identifier and its realized MR family fixed.

Each learner used seed 8316951, 5,000 observed Gaussian draws, 1,000 parents and one shared bank of 500 inner draws. Methods ran sequentially, each requesting 70 multisession workers. Each calibration worker used one numerical-library thread. The parent computation retains both MR terms, centered two-term IJ, finite-bank subtraction and fallbacks, and the ordinary influence-norm studentizer. The child-selected identity determines the centering at its immediate parent and the complement. Each target's finite roots determine its signed type-1 quantiles.

TIMING

S and C denote subgroup and complement. Pool is the initialized pool size. Active PIDs count distinct processes in the saved parent ledger. Times include fitting and inference through return. The two calibrated methods had the same usable counts for each target.

## Agreement with the completed v02 application

The comparison uses saved records after all three fresh analyses finished. Each row compares one identifier's subgroup and complement point estimates and two-sided limits. A difference of zero means equality at the precision stored in the CSV.

COMPARISONS

\\newpage

## Installed calls and reproduction

For a new analysis, supply ordinary `forestsearch()` data and search arguments to `mr_exp_forestsearch_ci()`. The three fixed application calls below share the study's `design.R` data and options. For your own cohort, pass your data frame and native options directly. The study script only prepares the GBSG data and arguments. For the isolated installation below, start R with its library on the search path.

```r
library(forestsearch)
base <- "development_experimental/learner_ci_2026-12-03"
source(file.path(base, "gbsg_70workers", "design.R"))
design <- gbsg_design()
one <- function(method)
  do.call(forestsearch::mr_exp_forestsearch_ci,
          c(design$options[[method]], list(calibration = design$calibration)))
forest <- one("forest")
dina   <- one("DINA")
grf    <- one("GRF")
mr_exp_summary(forest, requested_interval = "two-sided")$intervals
```

The standalone `examples.R` also provides `gbsg_example("forest")`, `gbsg_example("DINA")`, and `gbsg_example("GRF")` with explicit settings. The `--installed` application driver additionally enforces the native two-thread GRF fitting convention and writes complete and compact results. From the repository root, the following commands install this branch into the dedicated library and execute the three fits in a fresh results directory.

```sh
B=development_experimental/learner_ci_2026-12-03
S="$B/three_method_installed_ci"
W=dev/scratch/three_method_installed_ci
mkdir -p "$W/lib"
R CMD INSTALL --clean --library="$W/lib" .
export R_LIBS="$(pwd)/$W/lib"
bash "$S/run.sh" "$W/reproduction/results" "$W/reproduction/native"
```

Use the following commands for read-only inspection of the delivered records or to render the static report. The three RDS files in `$W/native` contain the full local results. Each method's `intervals.csv` has the log-HR estimates and available bounds, with unavailable reasons in the `reason` field. These records contain one fixed-draw result. Numerical precision was not assessed.

```sh
cat "$S/results/verification.txt"
Rscript --vanilla -e 'print(read.csv(commandArgs(TRUE)[1]))' \\
  "$S/results/forest/intervals.csv"
quarto render "$S/REPORT_three_method_installed_CI_API_v01.qmd" --no-execute
```

The installed fixture checks in `tests/testthat/test-mr-exp-forest-newdata.R` exercised equality at admission floors, first ties, missing values and no admissible candidate. A small new-data forest with no winner retained the cohort, recorded the entire cohort as its complement, and returned eight unavailable rows with reasons. Both focused tests passed. Saved-result verification checked target identities and treatment-arm counts, native MR estimates and limits, finite endpoints, all 1,000 indexed parents and target-specific usable roots. The full comparison is in `results/comparison_v02.csv`.
"""
    for key, value in (("RULES", "\n".join(rules)), ("CLINICAL", clinical), ("TIMING", timing),
                       ("COMPARISONS", comparisons)):
        text = text.replace("\n" + key + "\n", "\n" + value + "\n")
    if REPORT.exists() and REPORT.read_text() != text:
        raise FileExistsError(f"Preserving {REPORT}")
    REPORT.write_text(text)


if __name__ == "__main__":
    make_report()
