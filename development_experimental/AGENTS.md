# Reporting methodological studies

These conventions apply to subsequent experimental MR reports, simulations, figures and manuscript tables.

- Establish the estimand scale once. Use log hazard ratios for Cox, the original effect scale for OLS and the designated coefficient scale for other GLMs. Report estimates, bias, endpoints, width and distances on that scale. Studentization and standardized design gaps are separate calculations.
- Compute width as the two-sided upper limit minus its lower limit. For both the unadjusted and MR centers, compute the signed lower distance as center minus lower limit and the signed upper distance as upper limit minus center, within trial before averaging. Label which limits are one-sided and which are two-sided.
- Within each scenario and reporting target, average over selected identity. Show upper and lower coverage separately, two-sided coverage, covered and available counts, and Monte Carlo standard errors. Preserve distinct effect gaps, covariance configurations, and subgroup and complement targets.
- Use approximately three significant digits in reviewed summaries and retain full precision in numerical files. Use “subjects” and keep manuscript-style emphasis sparse.

## Simulation fidelity and estimation

Practical OLS, GLM and Cox simulations must call the same standalone observed-data analysis used on a clinical trial. Separate generation, inference and scoring in code. Estimate covariances, nuisance quantities, scales, selection and calibration from observed data alone. True effects, error or covariance parameters, gaps, hazards, optimal identities and all other DGM information belong only in scenario definition, data generation and post-inference evaluation. Never tune using evaluation coverage or true parameters. Label known-covariance Gaussian results as theoretical benchmarks. Obtain explicit authorization for oracle comparisons.

The ordinary SE is the norm of the fitted subject-level influence column. Use the native Cox robust and GLM leverage-adjusted conventions. The ordinary SE is a studentizer, with no claim that it estimates the sampling SD of the MR-adjusted estimator. Preserve both MR terms, the original two-term IJ, usable-draw denominators, finite-bank subtraction, variance-source fallback, immediate-parent target-specific centering and common subject-level Gaussian perturbations. At every stage the complement follows the selected subgroup. Keep one-term IJ and iterated calibration historical.

## Scope, computation and delivery

Prioritize general identifiers, larger and screened candidate families, forest search, GRF, DINA, Cox and GLM, including complements. Two-candidate closed forms, sorting and quadrature are reference tools. Preserve the general finite-bank computation. Clearly distinguish validation of the arithmetic from validation of identification and outcome-dependent gates. Report individual two-sided tail errors in addition to the coverage summaries above.

Work exclusively on the authorized experimental branch in the authorized repository. Preserve protected legacy R sources, master/main and earlier validated work. Use unique experimental function names. Access other repositories only with explicit authorization. Commit validated work locally. Pushing or merging requires explicit authorization. The experimental branch holds the authoritative implementation and reproducibility scripts.

Use deterministic dataset streams, dataset-level parallelism and controlled BLAS/OpenMP threading. Share intermediate calculations across methods and checkpoint substantial runs. Preserve completed results and repeat checks only to resolve a specific issue. Label computational checks, theoretical benchmarks and practical subject-level simulations distinctly.

Deliver consistent editable Quarto and rendered PDF reports, machine-readable results, reproducible code, frozen configurations and a compact review ZIP under `~/Downloads/mr_parallel/`. Maintain the underlying source in the repository.

## Reporting completion

Every substantive assessment, development, or simulation task must produce an editable QMD report, a rendered PDF, and a review ZIP, unless explicitly waived by the user. Save these with the task outputs and copy all three to ~/Downloads. Read-only assessment restrictions permit creation of the requested report. Before declaring completion, verify the PDF, ZIP contents, and Downloads copies. The final response must summarize the actual work and provide the exact deliverable paths. Report any missing deliverable as an incomplete task with its blocker.
