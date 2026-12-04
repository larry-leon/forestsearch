## Calibrated ordinary one-sided lower bounds

R denotes the specified-covariance Gaussian reference and T the saved 10,000 fitted trials at each gap. The GRF reference uses clinical ranking and its floor alone. Native GRF also applies the global discovery gate. DINA reference estimates condition on the realized assignment and folds from trial 1 at each gap, while the fitted trial series varies the allocation and refits the learner. Both trial analyses estimate subject influences and use finite banks. Coverage is conditional on an available lower limit. Distance is the unadjusted estimate minus that limit in mean-difference units (MD). The count gives covered trials over trials with a valid bound.

| Learner | Gap | Target | R (%) | T (%) | R dist. | T dist. | Covered/valid |
|-------|--:|---------:|----:|----:|------:|------:|------------:|
| DINA | -1 | selected | 94.4 | 94.3 | 4.7 | 4.7 | 9429/10000 |
| DINA | -1 | complement | 95.1 | 95.0 | 1.7 | 1.7 | 9498/10000 |
| DINA | 0 | selected | 94.5 | 94.6 | 5.1 | 5.2 | 9445/9986 |
| DINA | 0 | complement | 94.8 | 94.5 | 1.6 | 1.6 | 9432/9986 |
| DINA | +1 | selected | 94.5 | 95.0 | 5.1 | 5.2 | 9501/9999 |
| DINA | +1 | complement | 94.5 | 94.3 | 1.6 | 1.6 | 9428/9999 |
| GRF | -1 | selected | 94.4 | 94.3 | 4.7 | 4.7 | 9433/10000 |
| GRF | -1 | complement | 95.1 | 94.9 | 1.7 | 1.7 | 9486/10000 |
| GRF | 0 | selected | 94.5 | 94.4 | 5.1 | 5.2 | 9430/9994 |
| GRF | 0 | complement | 94.8 | 94.4 | 1.6 | 1.6 | 9439/9994 |
| GRF | +1 | selected | 94.5 | 94.9 | 5.1 | 5.2 | 9488/10000 |
| GRF | +1 | complement | 94.5 | 94.3 | 1.6 | 1.6 | 9428/10000 |


Mean selected-target truth uses cases with a valid lower bound. Two-term MR bias uses a finite point estimate and target truth. The reference mass is the fraction available for coverage. The final column counts fitted trials contributing to MR bias. The numerical tables also give quadrature evaluation counts, scramble SEs and empirical MCSEs.

| Learner | Gap | Target | Truth R / T | MR bias R / T | Valid mass | Bias N |
|-------|--:|---------:|----------:|---------------:|---------:|-----:|
| DINA | -1 | selected | 6.3 / 6.3 | 0.14 / 0.12 | 0.999964 | 10000 |
| DINA | -1 | complement | 1.5 / 1.5 | -0.0096 / -0.024 | 0.999961 | 10000 |
| DINA | 0 | selected | 3.8 / 3.8 | 0.33 / 0.28 | 0.998617 | 9986 |
| DINA | 0 | complement | 1.4 / 1.4 | -0.066 / -0.033 | 0.998603 | 9986 |
| DINA | +1 | selected | 6.2 / 6.2 | 0.010 / -0.062 | 0.999885 | 9999 |
| DINA | +1 | complement | 1.6 / 1.6 | 0.026 / 0.036 | 0.999885 | 9999 |
| GRF | -1 | selected | 6.3 / 6.3 | 0.13 / 0.11 | 0.999990 | 10000 |
| GRF | -1 | complement | 1.5 / 1.5 | -0.0091 / -0.021 | 0.999990 | 10000 |
| GRF | 0 | selected | 3.8 / 3.8 | 0.30 / 0.25 | 0.999352 | 9994 |
| GRF | 0 | complement | 1.4 / 1.4 | -0.059 / -0.026 | 0.999352 | 9994 |
| GRF | +1 | selected | 6.2 / 6.2 | 0.0026 / -0.074 | 0.999945 | 10000 |
| GRF | +1 | complement | 1.6 / 1.6 | 0.029 / 0.038 | 0.999945 | 10000 |


The largest absolute reference–trial coverage difference was 0.5 percentage points for the DINA selected at gap +1. The individual coverage SEs there were 0.0164 percentage points for numerical integration and 0.218 for trial sampling.

### DINA selection at a zero floor

The cells give the earlier high-resolution conditional Gaussian slice / fitted native DINA estimate. Selection uses every trial, and mean size uses returned subgroups.

| Gap | $g_1$ (%) | $g_2$ (%) | Other (%) | None (%) | Mean size |
|---|----------:|----------:|----------:|--------:|----------:|
| -1 | 15.2 / 15.1 | 47.6 / 48.4 | 37.2 / 36.5 | 0.0 / 0.0 | 87.0 / 87.2 |
| 0 | 47.9 / 48.6 | 36.0 / 35.4 | 16.0 / 15.9 | 0.1 / 0.1 | 84.0 / 83.5 |
| +1 | 82.4 / 82.7 | 9.7 / 9.6 | 7.8 / 7.7 | 0.0 / 0.0 | 66.9 / 67.1 |


In gap order -1, 0 and +1, the reference no-selection probability masses are 3.643e-05, 0.001395, 0.0001152. The native series recorded 0, 14 and 1 nonreturns out of 10,000 per gap.

## One threshold stress at zero gap

Both the DINA discovery and clinical floors are +3 MD. Full clinical uses the same ordered 22-row ledger and +3 MD clinical floor. The baseline design, means and covariance are shared. Selection probabilities include nonreturns.

| Procedure | $g_1$ (%) | $g_2$ (%) | Other (%) | None (%) | Mean size |
|-------------|--------:|--------:|--------:|-------:|--------:|
| DINA | 42.5 | 30.8 | 10.8 | 15.9 | 79.1 |
| Full clinical | 43.8 | 31.6 | 12.1 | 12.5 | 79.5 |


Target-specific means use available readings. Each complement follows its procedure’s winner. The root quantile uses signed ordinary-studentized parent roots.

| Quantity | DINA sub. | DINA comp. | Full sub. | Full comp. |
|------------------------------|--------:|---------:|--------:|---------:|
| Valid lower bound (%) | 84.1 | 84.1 | 87.5 | 87.5 |
| Truth (MD) | 3.9 | 1.4 | 3.8 | 1.4 |
| Unadjusted bias (MD) | 1.9 | -0.27 | 1.8 | -0.29 |
| MR bias (MD) | 0.33 | -0.12 | 0.17 | -0.090 |
| Selection correction (MD) | 1.1 | -0.16 | 1.3 | -0.25 |
| Fixed correction (MD) | 0.44 | 0.017 | 0.32 | 0.046 |
| Mean usable child probability | 0.885 | 0.885 | 0.908 | 0.908 |
| Mean valid-root probability | 0.885 | 0.885 | 0.908 | 0.908 |
| Mean signed 95th root quantile | 1.74 | 1.62 | 1.76 | 1.68 |
| Mean lower limit (MD) | 0.16 | -0.56 | -0.055 | -0.58 |
| Coverage (%) | 93.4 | 95.7 | 94.1 | 95.3 |
| Distance (MD) | 5.6 | 1.7 | 5.7 | 1.7 |


Discovery excluded at least one membership in 98.3% of states. The mean number excluded was 4.73 of seven memberships. The clinical perturbation winner belonged to an excluded membership on 14.1% of all state–draw pairs, or 16.4% conditional on a clinical return (return rate 85.9%).

| Membership | Whole cohort | $g_1$ | $g_2$ | 340 | 300 | 260 | 80 |
|------------|-----------:|----:|----:|---:|---:|---:|---:|
| Excluded (%) | 86.6 | 34.7 | 30.8 | 91.6 | 94.3 | 96.0 | 39.2 |


The procedures differed in membership or return status in 3.8% of all states. Full clinical alone returned a subgroup in 3.4%. Among states where both selected, the winning memberships differed in 0.5%.

The paired differences below are DINA minus full clinical. The first two columns condition on both procedures selecting, and the last two additionally require an identical winning membership. Each reading also requires the target-specific quantity under both procedures.

| Paired contrast | Both sub. | Both comp. | Same sub. | Same comp. |
|----------------------------------|--------:|---------:|--------:|---------:|
| True target (MD) | 0.00091 | 0.00013 | 0.0 | 0.0 |
| Selection correction (MD) | -0.17 | 0.083 | -0.17 | 0.082 |
| Fixed correction (MD) | 0.13 | -0.025 | 0.13 | -0.025 |
| Total correction (MD) | -0.041 | 0.057 | -0.043 | 0.057 |
| MR estimate (MD) | 0.040 | -0.058 | 0.043 | -0.057 |
| Signed 95th root quantile | -0.0155 | -0.0616 | -0.0155 | -0.0619 |
| Lower endpoint (MD) | 0.075 | 0.0098 | 0.078 | 0.011 |
| Coverage (percentage points) | -0.4 | 0.5 | -0.4 | 0.5 |
| Distance (MD) | -0.077 | -0.0099 | -0.078 | -0.011 |
| Mean absolute correction gap (MD) | 0.10 | 0.059 | 0.10 | 0.058 |
| Mean absolute lower-limit gap (MD) | 0.14 | 0.074 | 0.13 | 0.071 |


| Paired coverage subset | Subgroup valid mass | Complement valid mass |
|----------------------|------------------:|--------------------:|
| Both selected | 0.84090 | 0.84089 |
| Same membership | 0.83680 | 0.83680 |


With the same observed membership, discovery qualification changed the subgroup selection correction by -0.17 MD on average and the fixed correction by 0.13 MD. The mean absolute change in the lower limit was 0.13 MD for the subgroup and 0.071 MD for its complement. The two procedures retained different sets of candidates that could win in the perturbations.

## Numerical resolution of the calibrated ordinary reference

The table uses all three gaps and both targets for each learner. The absolute final resolution change and the standard error across independent final scrambles address separate aspects of numerical precision. Neither supplies a bound on quadrature error. The goal counts are entries meeting the indicated absolute criterion.

| Metric | Goal | Max shift | Cell of max shift | Max SE | Shift pass | SE pass |
|-------------|---:|--------:|-----------------:|------:|---------:|------:|
| Coverage (pp) | 0.05 | 0.0659 | GRF, 0, selected | 0.0222 | 9/12 | 12/12 |
| Distance (MD) | 0.03 | 0.00109 | DINA, -1, selected | 0.0014 | 12/12 | 12/12 |
| MR bias (MD) | 0.01 | 0.00352 | DINA, -1, selected | 0.00257 | 12/12 | 12/12 |


The coverage shift or scramble SE exceeded 0.05 percentage points for 3 of the 12 primary entries (DINA 0 selected, 0 complement and GRF 0 selected). The last calibration-only refinement (fine to tail) exceeded 0.05 pp in 2 of 12 cells. Of these, 1 met the absolute-shift goal on the final outer refinement. The last inner-only refinement (base to inner) exceeded 0.05 pp in 0 of 12 cells. Of these, 0 met the absolute-shift goal on the final outer refinement.

For each successive pair of resolutions, the following entries give the largest absolute shift across primary cells, with its paired scramble SE in parentheses. The signed quantile and lower-limit columns compare their target-specific means. Each comparison pools the ratio of sums over the common scramble IDs. The paired SE is calculated from the difference of the two ratio-linearized scramble contributions. Full-precision cell and stress comparisons are in `calibration_sensitivity.csv`.

| Resolution pair | Coverage (pp) | Distance (MD) | MR bias (MD) | Signed $q_{.95}$ | Lower (MD) |
|---------------|--------------:|-----------------:|-----------------:|------------------:|------------------:|
| base to inner | 0.0307 (0.0242) | 0.00599 (0.00448) | 0.0115 (0.0102) | 0.00794 (0.00475) | 0.00599 (0.00448) |
| inner to cal | 0.155 (0.1) | 0.0059 (0.00329) | 0 (0) | 0.00251 (0.00147) | 0.0059 (0.00329) |
| cal to fine | 0.133 (0.0804) | 0.00297 (0.00112) | 0.00511 (0.00309) | 0.000265 (0.000328) | 0.00387 (0.00145) |
| fine to tail | 0.0805 (0.0269) | 0.00257 (0.00157) | 0 (0) | 0.00206 (0.00106) | 0.00257 (0.00157) |
| tail to final | 0.0659 (0.0469) | 0.00109 (0.000282) | 0.00352 (0.000792) | 7.58e-05 (6.88e-05) | 0.000883 (0.000655) |


MR bias in the earlier / current Gaussian calculations is shown in MD. The earlier DINA calculation shares outer scramble streams with the current one. The earlier GRF clinical-only calculation used separate streams.

| Learner | Target | Gap -1 | Gap 0 | Gap +1 |
|-------|---------:|----------------:|--------------:|--------------:|
| DINA | complement | -0.011 / -0.0096 | -0.066 / -0.066 | 0.025 / 0.026 |
| DINA | selected | 0.15 / 0.14 | 0.33 / 0.33 | 0.011 / 0.010 |
| GRF | complement | -0.0085 / -0.0091 | -0.059 / -0.059 | 0.027 / 0.029 |
| GRF | selected | 0.13 / 0.13 | 0.30 / 0.30 | 0.0036 / 0.0026 |


For the DINA subgroup at gap +1 the earlier estimate was 0.011473 MD, including an inner-resolution change of 0.0035 MD (paired SE 0.00121). The present estimate is 0.010324 MD. The current-minus-earlier difference on common scrambles is -0.00115 MD (paired SE 0.00154). In the present base-to-inner check, the change was 0.00901 MD (paired SE 0.0074).

### Precision of the threshold stress

The last refinement (tail to final) supplies the signed coverage shift and final scramble SE in percentage points. The calibration-only comparison (fine to tail) holds outer states and inner integration fixed. Its columns give signed changes in coverage (pp), mean MR bias and mean lower limit (MD). For the paired subsets, the last two quantities refer to the DINA-minus-full MR estimate and lower limit. The last column requires both the final absolute shift and final SE to meet 0.05 pp.

| Procedure or pair | Target | Last pp | SE pp | Cal. pp | Cal. MR | Cal. lower | Pass |
|-----------------|---------:|-------:|-----:|-------:|------:|---------:|---:|
| DINA | selected | 0.0706 | 0.0173 | 0.029 | 0 | 0.000891 | no |
| DINA | complement | -0.00209 | 0.0186 | 0.027 | 0 | 0.000138 | yes |
| Full | selected | 0.0571 | 0.0215 | -0.00462 | 0 | 0.000254 | no |
| Full | complement | 0.0215 | 0.0254 | -0.0178 | 0 | 0.000157 | yes |
| Both selected | selected | 0.0119 | 0.0213 | 0.0338 | 0 | 0.000671 | yes |
| Both selected | complement | -0.0118 | 0.0316 | 0.0473 | 0 | -2.23e-05 | yes |
| Same winner | selected | 0.0119 | 0.0214 | 0.034 | 0 | 0.000686 | yes |
| Same winner | complement | -0.0139 | 0.0307 | 0.0475 | 0 | -1.08e-05 | yes |


For each procedure, the following checks require both the final absolute shift and its final-estimate scramble SE to meet the corresponding precision target.

| Procedure | Target | Coverage, 0.05 pp | Distance, 0.03 MD | MR bias, 0.01 MD |
|---------|---------:|----------------:|----------------:|---------------:|
| DINA | selected | no | yes | yes |
| DINA | complement | yes | yes | yes |
| Full | selected | no | yes | yes |
| Full | complement | yes | yes | yes |


## GRF clinical-only lower bounds

Each cell gives reference / fitted native trial. Selection includes all trials. The clinical-only probabilities integrate the common normal shift exactly at each residual quadrature node. The native trial estimators include the global DR gate.

| Gap | $g_1$ (%) | $g_2$ (%) | Other (%) | None (%) | Mean size |
|---|----------:|----------:|----------:|--------:|----------:|
| -1 | 15.2 / 15.1 | 47.6 / 48.4 | 37.2 / 36.5 | 0.0 / 0.0 | 87.0 / 87.2 |
| 0 | 47.9 / 48.7 | 36.0 / 35.4 | 16.0 / 15.9 | 0.1 / 0.1 | 83.9 / 83.4 |
| +1 | 82.4 / 82.8 | 9.7 / 9.6 | 7.8 / 7.7 | 0.0 / 0.0 | 66.9 / 67.0 |


In gap order -1, 0 and +1, the GRF clinical-only no-return probability masses are 9.897e-06, 0.0006432, 5.568e-05. The native series recorded 0, 6 and 0 nonreturns out of 10,000 per gap.

### Unadjusted

| Gap | Target | Bias (MD) | Coverage (%) | Distance (MD) | T covered/valid |
|---|---------:|------------:|-----------:|------------:|--------------:|
| -1 | selected | 1.1 / 1.1 | 89.3 / 89.2 | 3.6 / 3.6 | 8923/10000 |
| -1 | complement | -0.26 / -0.27 | 97.1 / 97.4 | 1.9 / 1.9 | 9737/10000 |
| 0 | selected | 1.5 / 1.5 | 88.2 / 88.8 | 3.8 / 3.8 | 8878/9994 |
| 0 | complement | -0.42 / -0.40 | 98.0 / 98.1 | 1.9 / 1.9 | 9807/9994 |
| +1 | selected | 0.87 / 0.83 | 91.0 / 91.8 | 4.1 / 4.2 | 9178/10000 |
| +1 | complement | -0.22 / -0.21 | 96.8 / 96.8 | 1.8 / 1.8 | 9681/10000 |


### MR-IJ normal

| Gap | Target | Bias (MD) | Coverage (%) | Distance (MD) | T covered/valid |
|---|---------:|---------------:|-----------:|------------:|--------------:|
| -1 | selected | 0.13 / 0.11 | 99.8 / 99.8 | 7.1 / 7.1 | 9981/10000 |
| -1 | complement | -0.0085 / -0.021 | 99.8 / 99.7 | 3.3 / 3.3 | 9974/10000 |
| 0 | selected | 0.30 / 0.25 | 99.8 / 99.7 | 7.2 / 7.3 | 9969/9994 |
| 0 | complement | -0.059 / -0.026 | 99.8 / 99.8 | 3.1 / 3.1 | 9978/9994 |
| +1 | selected | 0.0036 / -0.074 | 99.9 / 99.9 | 7.7 / 7.8 | 9989/10000 |
| +1 | complement | 0.027 / 0.038 | 99.8 / 99.8 | 3.2 / 3.2 | 9984/10000 |
