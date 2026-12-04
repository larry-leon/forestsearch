# Worked Cox application, 2026-12-04

Before running precision chains, fix the two native Cox analyses in `../examples.R` on its first 180 saved trial subjects. The fixture SHA-256 is `309c8eff31dffba77ae90b0f13ecccef104fcd5b1e7d9fe845527a6c368d5f0b`. The reviewed requested-interval implementation is `e36f5049`, an ancestor of the starting checkout `d591412b`.

Request two-sided 95% intervals for the selected subgroup and its induced complement. Calibrated ordinary drives the decision, and calibrated IJ is a supporting method. Assess the lower and upper endpoints separately on the working log-hazard-ratio scale. Exponentiate the independent final estimates and limits for display.

| Rung | Observed | Calibration parents | Shared inner |
|---|---:|---:|---:|
| A | 2,000 | 500 | 500 |
| B | 5,000 | 1,000 | 5,000 |
| C | 10,000 | 4,000 | 10,000 |

Master seed 20261204, L'Ecuyer-CMRG stream group 3 for DINA and 4 for GRF. Reserve the ninth stream within each group for reporting and use the first eight for diagnostics. Use separate observed, parent and shared-inner substreams with paired prefixes between rungs. Keep the entire fit and ordered candidate family fixed. Stop at B only if all four required calibrated ordinary target/endpoint combinations have eight finite endpoints and eight paired refinements and both the single-endpoint SD and absolute mean change are at most 0.05 of the target's fitted ordinary SE. Otherwise advance that learner to C and report its measured precision at the ceiling. Run each independent reporting stream once at its selected rung.

Use a shared limit of 32 outer-chain workers on the current host, nice 15, with one numerical-library thread per worker and the examples' sequential native learner settings. Preflight found 128 logical CPUs, 64 physical cores and 104 GiB of 251 GiB available. The one-minute load was 91.4. The 88 nice-5 R processes accounted for approximately 88 CPU equivalents in aggregate. The helper reduces the pool to the number of remaining independent jobs. Preserve the existing campaigns.
