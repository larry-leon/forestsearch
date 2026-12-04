"""Build a frozen, independently renderable QMD from a Table 1 aggregate export."""

import argparse
import csv
from datetime import date
from pathlib import Path

STUDY = Path(__file__).resolve().parent
LEARNERS = ("GRF", "DINA")
GAPS = (-1, 0, 1)
TARGETS = ("selected", "complement")
METHODS = ("Unadjusted", "MR-IJ normal", "Calibrated IJ", "Calibrated ordinary")
POINTS = ("Unadjusted", "MR")
PAGE = r"\newpage"


def read_csv(directory, name):
    with (directory / f"{name}.csv").open(newline="") as stream:
        return list(csv.DictReader(stream))


def index(rows, *keys):
    result = {tuple(row[key] for key in keys): row for row in rows}
    if len(result) != len(rows):
        raise ValueError(f"Repeated cells in {keys}")
    return result


def fmt(value, percent=False):
    if value == "":
        return "unavailable"
    x = float(value)
    return f"{x:.1f}" if percent else f"{x:#.2g}".removesuffix(".")


def table(headers, rows):
    first_width = 27 if headers[0] in {"Metric", "Selected subgroup", "Complement"} else 8
    alignment = "|:" + "-" * first_width + "|" + "-------:|" * (len(headers) - 1)
    return "\n".join(
        ["| " + " | ".join(headers) + " |", alignment]
        + ["| " + " | ".join(map(str, row)) + " |" for row in rows]
    )


def build(source, edition, stamp, version):
    selected = index(read_csv(source / "results", "selection"), "learner", "k")
    summary = index(read_csv(source / "results", "summary"), "learner", "target", "metric", "method", "k")
    avail = index(read_csv(source / "results", "availability"), "learner", "target", "method", "k")
    preflight = index(read_csv(STUDY / "results", "configuration_check"), "learner")
    settings = {r["setting"]: r["value"] for r in read_csv(STUDY / "results", "production_settings")}
    slots = [(learner, str(k)) for learner in LEARNERS for k in GAPS]
    if set(slots) != set(selected):
        raise ValueError("Expected one selection record per learner and gap.")
    attempted = [int(selected["GRF", str(k)]["n_attempted"]) for k in GAPS]
    if any(not (0 < n <= 10000) for n in attempted) or any(
        int(selected["DINA", str(k)]["n_attempted"]) != n for k, n in zip(GAPS, attempted)
    ):
        raise ValueError("Invalid paired completion counts.")
    checkpoint = edition == "checkpoint"
    fixed_prefix = checkpoint and (source / "results/checkpoint_records.rds").is_file()
    if fixed_prefix and len(set(attempted)) != 1:
        raise ValueError("Fixed-prefix checkpoint counts must agree across gaps.")
    if checkpoint == all(n == 10000 for n in attempted):
        raise ValueError("The requested edition disagrees with the completed trial counts.")

    def cell(learner, target, metric, method, k):
        return summary[learner, target, metric, method, str(k)]

    paragraphs = []
    add = paragraphs.append
    subtitle = "Production checkpoint" if checkpoint else "Completed production campaign"
    add(f"""---
title: "One-sided lower bounds after GRF and DINA subgroup selection"
subtitle: "{subtitle} | Table 1 simulation study"
date: "{stamp}"
date-format: "MMMM D, YYYY"
format:
  pdf:
    pdf-engine: pdflatex
    documentclass: article
    papersize: letter
    fontsize: 10pt
    geometry: margin=0.85in
    colorlinks: true
    keep-tex: false
---
""")
    for j, learner in enumerate(LEARNERS, 1):
        if j > 1:
            add(PAGE)
        add(f"## Table {j}. {learner} selected subgroup")
        if j == 1:
            total = f"{sum(attempted):,}"
            sizes = ", ".join(f"{n:,}" for n in attempted)
            if checkpoint:
                add(f"This checkpoint includes {total} completed paired trials. At $k=-1,0,+1$, "
                    f"respectively, this edition scores {sizes} of the planned 10,000 trials per gap. "
                    "The two tables use the same frozen set of trial IDs. These interim estimates can "
                    "change as the remaining trials finish.")
            else:
                add(f"Both learners analyzed the same 10,000 independently generated trials at each gap "
                    f"({total} paired trials overall). The columns report each gap separately.")
        fragment = (source / f"table_{learner.lower()}.qmd").read_text().strip().splitlines()
        if (fragment[0] == f"**{learner} interim checkpoint summary.**") != checkpoint:
            raise ValueError(f"{learner} table edition does not match the source counts.")
        if checkpoint:
            fragment = fragment[2:]
        if not fragment[0].startswith("| Quantity") or sum(" |" in line for line in fragment) != 19:
            raise ValueError(f"Unexpected {learner} table fragment.")
        add("\n".join(fragment))
        size_result = [selected[learner, str(k)] for k in GAPS]
        def counts(key):
            return ", ".join(f"{int(row[key]):,}" for row in size_result)
        add(f"At $k=-1,0,+1$, respectively, {learner} selected a subgroup in {counts('n_selected')} "
            f"trials. No subgroup was selected in {counts('n_none')} trials. Analysis errors "
            f"accounted for {counts('n_error')} further trials.")
        biases = [fmt(cell(learner, "selected", "bias", p, 0)["estimate"]) for p in POINTS]
        point_text = f"At $k=0$, unadjusted bias was {biases[0]} and MR bias was {biases[1]}."
        def percent(metric, method, gap):
            value = cell(learner, "selected", metric, method, gap)["estimate"]
            return fmt(value, True) + "%" if value else "unavailable"
        p1 = [percent("selection_probability", "g1", k) for k in (-1, 1)]
        point_text += f" Selection of $g_1$ was {p1[0]} at $k=-1$ and {p1[1]} at $k=+1$."
        coverage = [percent("lower_coverage", "Calibrated IJ", k) for k in GAPS]
        point_text += " Calibrated IJ coverage across the three gaps was " + ", ".join(coverage) + "."
        errors = [float(cell(learner, "selected", "lower_coverage", m, k)["mcse"])
                  for k in GAPS for m in METHODS if cell(learner, "selected", "lower_coverage", m, k)["mcse"]]
        if errors:
            point_text += (f" Monte Carlo standard errors for the available selected-subgroup coverage "
                           f"estimates range from {min(errors):.2f} to {max(errors):.2f} percentage points.")
        add(point_text)

    add(PAGE)
    add("## Trial design and native analysis")
    add(r"""A trial has 400 subjects. The fixed strata $(X_1,X_2)=(1,1),(1,0),(0,1),(0,0)$ contain 20, 40, 80 and 260 subjects, respectively. Half of every stratum is assigned treatment by random permutation. Each subject contributes $Y=A\gamma(X)+\varepsilon$, with independent $\varepsilon\sim N(0,100)$. With $\tau=\sqrt{8}$, the respective stratum effects are
$$
8,\quad 2+1.5\tau\max(k,0),\quad 3+1.25\tau\max(-k,0),\quad 1.
$$
The mean differences in $g_1=\{X_1=1\}$ and $g_2=\{X_2=1\}$ are therefore $4+\tau\max(k,0)$ and $4+\tau\max(-k,0)$. Each learner searches on both observed covariates. Only the scoring step uses $\gamma$.""")
    add(r"""**Learners.** Each trial refits both native learners and uses clinical mean-difference ranking (`maxeff`), a zero clinical-effect floor, an inclusive minimum of 60 subjects and the native tie order. Optional near-duplicate pruning is off. Both learners receive unchanged $Y$ and $A$, with `adverse_outcome=TRUE` to report treated minus control.""")
    add(r"""DINA uses a Gaussian identity-link fit with a linear baseline, logistic propensity and two balanced cross-fitting folds. Its depth-two search uses single cuts and the 0.1 to 0.9 pair cutpoint grid. The candidate's mean oriented discovery score must be nonnegative before clinical ranking. A whole-cohort winner has an empty complement.""")
    add(r"""GRF uses frontier selection, depth two, fixed propensity 0.5, 2,000 causal trees, 500 nuisance trees and no tuning. Native single cuts use type-7 deciles and paired cuts use the 0.2, 0.4, 0.6 and 0.8 quantiles, with candidate size at most 399. The global gate opens when any size-qualified candidate has a nonnegative doubly robust control-minus-treated discovery score on the internally negated outcome. Clinical ranking then includes eligible candidates that individually missed that discovery threshold.""")
    add(r"""**Inference.** The native `mr_exp_forestsearch_ci()` analysis conditions on each learner's realized candidate family within a trial. Discovery is fitted anew across trials. The observed Gaussian bank has 2,000 draws, with 500 outer and 500 inner draws for calibration. Both calibrated methods use shared banks and the same MR numerator. Selection is replayed within this realized family, and the complement follows the chosen identity. The calculation preserves both MR terms and the centered two-term IJ, target-specific usable sets and denominators, child-selected immediate-parent centering, finite-bank variance subtraction and fallback, ordinary influence-norm studentization, and signed type-1 calibration quantiles.""")
    add(PAGE)
    add("## Interpretation and checks")
    add(r"""Membership equality identifies $g_1$ and $g_2$ even when the learner supplies multiple labels for the same subjects. All other returned memberships count as “Other selected subgroup.” Selection probabilities use every completed attempt in this edition, including errors and no selection. Mean size conditions on a returned subgroup.""")
    add(r"""For each selected set $H$, its true effect $\beta_H$ averages the fixed subject-level $\gamma(X_i)$ over $H$. The complement uses its own subjects and truth. Bias averages each finite point estimate minus that target's truth. Nominal 95% lower-bound coverage counts $L\leq\beta_H$ among trials with both a finite one-sided `lower_95` and truth. Distance averages the unadjusted estimate minus $L$ within trials returning both. This reference estimate applies to all four methods, including MR-centered bounds. A missing upper endpoint leaves eligibility for lower-bound scoring unchanged. An analysis error, empty target or unavailable method contributes to the appropriate nonreturn counts.""")
    add(r"""Within each gap and learner the Monte Carlo standard error for coverage or selection probability is $100\sqrt{\hat p(1-\hat p)/m}$ percentage points, with $m$ valid trials. Bias, mean size and distance use the sample standard deviation divided by $\sqrt{m}$. A coverage estimate of 0% or 100% gives a zero plug-in standard error in a finite sample. Trials are independent across replicate IDs. The paired learner analyses share their trial data, so an uncertainty estimate for their difference would require the within-trial covariance.""")
    add("### Configuration check")
    rows = []
    for learner in LEARNERS:
        q = preflight[learner,]
        rows.append([learner, q["family_rows"], q["distinct_memberships"], q["g1_rows"],
                     q["g2_rows"], q["selected_n"], q["min_calibration_roots"]])
    add(table(["Learner","Family rows","Distinct sets",r"$g_1$ rows",r"$g_2$ rows","Winner size","Min. roots"], rows))
    md_err = max(float(q["max_raw_md_error"]) for q in preflight.values())
    score_err = max(float(q["max_discovery_orientation_error"]) for q in preflight.values())
    add(f"The separate fixed-seed check retained the 60-subject candidate in both learners and matched "
        f"all native clinical estimates to raw treated-minus-control contrasts within {md_err:.2g}. "
        f"Reconstructed discovery scores agreed within {score_err:.2g}. Both targets returned all four "
        "one-sided lower bounds on this check. The aggregation check exercises method-specific missingness, "
        "coverage at equality, signed distances, selection errors and rejection of partial final exports.")
    add("These simulations characterize the declared two-biomarker Gaussian trial design and the native "
        "within-trial family conditioning. Different families, other outcome types, or calibration that "
        "reselects discovery candidates under perturbation require their own evaluation.")

    add(PAGE)
    add("## Valid trials by reporting target")
    add("Each entry is the exact number of trials contributing to the indicated table cell. "
        "Columns within a learner follow the gap order $-1,0,+1$.")
    headers = ["Metric"] + [l + " $" + (f"{k:+d}" if k else "0") + "$" for l in LEARNERS for k in GAPS]
    labels = [("bias", m, f"{m} bias") for m in POINTS]
    labels.extend((metric, m, f"{m} {label}")
                  for metric, label in [("lower_coverage", "coverage"), ("lower_distance", "distance")]
                  for m in METHODS)
    for target in TARGETS:
        add(f"### {'Selected subgroup' if target == 'selected' else 'Induced complement'}")
        rows = [[name] + [cell(l, target, metric, m, k)["n_valid"] for l, k in slots]
                for metric, m, name in labels]
        add(table(headers, rows))
    add("The full-precision summary records total nonreturns and missing results among trials with "
        "a selected subgroup. Selection-probability denominators and the denominator for mean size are "
        "the attempted and selected counts in the main tables' accompanying text, respectively.")

    add(PAGE)
    add("## Supporting results for the induced complement")
    add("Effects and distances use the outcome's original mean-difference scale. Coverage is a percentage. "
        "An empty complement has no true mean difference.")
    vals = []
    for metric, m, name in labels:
        vals.append([name] + [fmt(cell(l, "complement", metric, m, k)["estimate"], metric == "lower_coverage")
                              for l, k in slots])
    add(table(headers, vals))
    add("### Trials whose lower bound covered the target truth")
    add("Divide each count by its corresponding coverage denominator in the preceding section.")
    for target in TARGETS:
        rows = [[m] + [avail[l, target, m, k]["n_covered"] for l, k in slots] for m in METHODS]
        add(table(["Selected subgroup" if target == "selected" else "Complement"] + headers[1:], rows))

    add(PAGE)
    add("## Reproducing the tables")
    add(f"The trial analysis uses forestsearch {settings['forestsearch_version']} "
        f"and grf {settings['GRF_version']}. "
        "The native integration commit is `dac424ea` on `experimental/mr-development`. "
        "The trial runner and scoring scripts are at `8821b4b4`. "
        "The study directory is `development_experimental/learner_table1_2026-12-03/`.")
    add("The controller assigns a distinct L'Ecuyer-CMRG data stream to each gap and replicate "
        "from master seed 681203. For each learner and key, `learner_table1_seeds()` supplies separate "
        "seeds for fitting, observed MR multipliers and calibration. Each trial worker uses one numerical-"
        "library thread, with GRF capped at two threads. Checkpoints appear atomically after both learner "
        "records for an ID are complete. Resumption reuses completed IDs. "
        "Returned no-selection and error records are retained.")
    add(r"""From the repository root, these commands run the saved checks, launch or resume production, and aggregate the completed campaign.

```bash
study=development_experimental/learner_table1_2026-12-03
Rscript --vanilla "$study/check_aggregation.R"
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  _R_CHECK_LIMIT_CORES_=TRUE Rscript "$study/check_configuration.R"
bash "$study/run.sh" launch 28
bash "$study/run.sh" status
# After all 30,000 paired trial records are present:
bash "$study/finish.sh" final --downloads
```""")
    if fixed_prefix:
        add(f"This checkpoint includes replicate IDs 1 through {attempted[0]:,} in every gap. "
            "The review ZIP contains the complete subset as `results/checkpoint_records.rds`. "
            f"The production command for this fixed prefix is `bash \"$study/finish.sh\" checkpoint "
            f"{attempted[0]} --downloads`. "
            "To rescore the archived records in a fresh directory, use `aggregate.R --preview` with "
            "the RDS file and the destination as its two positional arguments.")
    elif checkpoint:
        add("This edition uses a frozen interim export. To take a later snapshot from the available "
            "checkpoints, run `Rscript --vanilla \"$study/aggregate.R\" --preview`, then run "
            "`build_report.py --edition checkpoint` with the preview directory as `--input`. "
            "A later snapshot may contain further completed IDs.")
    else:
        add("Pass `results/production_records.rds` and a fresh output directory to `aggregate.R` "
            "to reproduce the tables. Run `build_report.py --edition final` with that directory as `--input`.")
    add("The downloadable review ZIP includes each table's contributing-trial counts with the "
        "full-precision estimates. The supporting export includes `table_grf.qmd` and `table_dina.qmd` for manuscript inclusion. "
        "Under `results/`, `selection.csv` records all selection dispositions, `summary.csv` records "
        "estimates, valid-trial counts and Monte Carlo standard errors for both targets, "
        "`availability.csv` counts finite lower bounds and covered trials by target and method, and "
        "`nonreturns.csv` records the reason and count for each missing result. "
        "`production_settings.csv` and `configuration_check.csv` record the native settings and "
        "small-check results.")
    add(f"*Edition v{version:02d}, {stamp}.*")
    return "\n\n".join(paragraphs).rstrip() + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edition", required=True, choices=["checkpoint", "final"])
    parser.add_argument("--input", type=Path)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--date", type=date.fromisoformat, default=date(2026, 12, 3))
    parser.add_argument("--version", type=int, default=1)
    args = parser.parse_args()
    if args.version < 1:
        parser.error("Version must be positive.")
    checkpoint = args.edition == "checkpoint"
    source = args.input or (STUDY / "campaign/preview" if checkpoint else STUDY)
    destination = args.output_dir or source
    stem = "REPORT_DINA_GRF_Table1" + ("_checkpoint" if checkpoint else "")
    qmd = destination / f"{stem}_{args.date}_v{args.version:02d}.qmd"
    content = build(source, args.edition, args.date, args.version)
    destination.mkdir(parents=True, exist_ok=True)
    if qmd.exists():
        if qmd.read_text() != content:
            parser.error(f"Existing {qmd.name} differs. Choose the next version.")
    else:
        with qmd.open("x") as stream:
            stream.write(content)
    print(qmd.resolve())


if __name__ == "__main__":
    main()
