# Fixed-fit complete-bank design

Frozen before examining new endpoints on 2026-12-04. Reuse the zero-gap configuration-check dataset with seed 112623. Use the original DINA fit seed 1000021 and GRF fit seed 1000024. Each fit selects the 60 subjects with X1=1 and their complement of 340 subjects. Reconstruct each fit once if needed.

Use master seed 20261204, L'Ecuyer-CMRG, Inversion, Rejection. Assign successive streams 1–9 to DINA and 10–18 to GRF. In each group the first eight are diagnostic, the ninth is reserved for independent reporting. Within each stream use its start, first substream advance and second substream advance for observed, parent and shared-inner Gaussian matrices, in that order. Increasing a bank extends its column prefix. No data or learner seed enters this stream schedule.

| Rung | Observed | Parents | Shared inner |
|---|---:|---:|---:|
| A | 2,000 | 500 | 500 |
| B | 5,000 | 1,000 | 5,000 |
| C | 10,000 | 4,000 | 10,000 |

Run A and B on both fixed fits. At B compare the eight one-sided 95% calibrated ordinary lower endpoints per target. Require all eight endpoints at both rungs, a positive fixed ordinary influence norm, single-chain endpoint SD at most 0.05 of that norm, and absolute mean paired B-minus-A change at most 0.05 of the norm. If either target falls short, evaluate C for that fit and compare C with B under the same criteria. Stop at C regardless. Use the reserved reporting stream exactly once at the chosen configuration. Use calibrated IJ as a supporting assessment. Preserve native target availability separately. Endpoint sensitivity assesses integration precision conditional on these fitted data.
