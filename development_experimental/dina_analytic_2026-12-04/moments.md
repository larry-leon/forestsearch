# Gaussian moments for native fixed-family MR and the centered two-term IJ

For one observed state, keep every ordered row of the realized discovery-qualified DINA family. Write the fitted clinical coefficients as $x_j$ and their perturbations as $D_j=a_j^T Z$ for a standard Gaussian vector $Z$. The supplied loadings reproduce the specified covariance with the same multiplier across all coordinates. The Gaussian integral applies to that specified law. The analytic operating-characteristic driver uses the known clinical covariance of the four stratum mean differences. The native trial analysis estimates its subject influences and uses finite banks.

The observed winner $h$ is the first maximum of the admitted $x_j$. For replay, row $j$ wins if $x_j+D_j$ reaches the common clinical floor and dominates all other scores. The first row wins exact ties. The remaining region contains no winner. Optional unrestricted replay omits the floor. The full-family test includes all 22 ordered native rows, including exact duplicate memberships, a whole-population row and its empty complement. Each duplicate after its first identical qualifying row has zero winning mass. No membership-distance rule enters the calculation.

For a reporting target with coefficient $y_j$ and perturbation $T_j=b_j^T Z$, let $U$ be the union of regions whose winner has a finite reporting coordinate and loading. The observed target at $h$ must also exist. For the subgroup use its clinical ranking coordinate. For the complement use the complement of that same winner, dropping a draw when its complement is unavailable. An absent observed winner or missing observed target yields unavailable MR and IJ. An empty complement can still leave the subgroup result available. The engine reports mass on $U$ and the unconditional no-winner mass separately.

## Conditional correction and IJ

For each winner region $R_j$ define

$$
 p_j=P(R_j),\qquad m_j=E[Z1_{R_j}],\qquad Q_j=E[ZZ^T1_{R_j}].
$$

Below, all sums run over target-usable identities. Write $p=\sum p_j$, $\bar z=\sum m_j/p$. The two corrections and MR point estimate are

$$
 B_s=\frac{\sum_j b_j^Tm_j}{p},\qquad
 B_f=b_h^T\bar z,\qquad
 \widehat\beta_{MR}=y_h-B_s-B_f.
$$

On usable draws the native residual is $r=B_s+B_f-(b_W+b_h)^TZ$, with zero conditional mean. The covariance of the multiplier with its negative is

$$
 C=\frac1p\sum_j Q_j(b_j+b_h)-\bar z(B_s+B_f).
$$

The squared norm $C^TC$ gives the infinite-bank raw two-term IJ variance. An orthonormal projection of subject multipliers onto the joint clinical loading space preserves this norm, since components perpendicular to that space are independent of all clinical perturbations. If the ranking loading span leaves an orthogonal target component $v_j$, the implementation integrates it exactly. Its addition to $C$ is $v_h+\sum p_jv_j/p$. This keeps target variance that cannot be reconstructed from ranking coordinates alone. With a stable, always-usable single winner, $C=2b_h$, so the IJ variance is **four times** the ordinary influence variance. A singleton with an active floor conditions on passing it and can have a different variance.

The native formulas appear in `R/fs_mr_inference.R`, including `.fs_mr_ij_var()` and `.fs_mr_se_from_ij()`. At finite bank size $B_U$, the package subtracts $n E_B[r^2\mid U]/B_U$ from its raw variance and falls back to positive raw IJ, then to the ordinary scale. For the ideal infinite bank this subtraction vanishes at fixed subject count and positive usable mass. The analytic engine returns the square root of the ideal IJ variance, with ordinary fallback at zero. A numerical integration-node count has no role in the finite-bank correction.

## Region integration

The engine maps the inequalities to an orthonormal basis for their span. For unrestricted ranking, subtracting one common loading from all ranking scores reduces the dimension further, while each reporting loading retains that component. Conditional on all but one independent normal coordinate $t$, each score is affine in $t$. The upper envelope partitions the real line into winner intervals. A final constant line implements the common floor and loses ties to candidate lines. Every interval $(l,u)$ contributes the exact standard-normal integrals

$$
 P=\Phi(u)-\Phi(l),\qquad M=\phi(l)-\phi(u),\qquad
 S=P+l\phi(l)-u\phi(u).
$$

These integrate $1,t,t^2$ with respect to Gaussian probability. The remaining coordinates use reproducible scrambled Sobol nodes. Their cross products with $P,M,S$ provide all raw projected moments. The exact sum identities $\sum m_j=0$ and $\sum Q_j=I$, including the no-winner region, act as control variates in the predetermined observed region. Rank-zero and rank-one inequalities yield direct deterministic calculations. The rank tolerance is matrix dimension times floating-point machine epsilon times the largest singular value. Ordered duplicate rows remain available for selection and reporting.

## Reproduction and numerical checks

Run from the checkout root with a C++ compiler, NumPy and SciPy installed.

```bash
PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 development_experimental/dina_analytic_2026-12-04/check_moments.py
```

The unrestricted two-candidate bias benchmark in `dev/identifier-alignment/verification/verify_closedform_fixture.R` is $\tau\phi((x_1-x_2)/\tau)$ for $\tau=\|a_1-a_2\|$. The checks also evaluate its closed-form centered IJ, targets with loadings outside the ranking span, the active-floor truncated-normal singleton, deterministic ties, exact floor equality, no winner, empty family and unavailable complements. Independent two-candidate adaptive quadrature integrates each winner conditional on its own score. A second reference integrates the original four independent Gaussian coordinates directly, applies the native maximum and floor, and computes both target-specific residual covariances. It uses four separate scrambles of $2^{18}$ points each at one specified clinical state. The 22-row test compares both target-specific usable probabilities, both biases, and the IJ scales against this reference.

The 72 numerical comparisons in `results/moment_checks.csv` passed. The maximum unrestricted two-candidate closed-form difference was $4.44\times10^{-16}$. Against independent adaptive quadrature, the largest discrepancy was 0.0003001 at $2^{15}$ remaining-coordinate nodes. With four scrambles and $2^8$, $2^{10}$ and $2^{12}$ nodes per scramble, the maximum full-family discrepancies were 0.02283, 0.005592 and 0.001127. These checks assess region integration and ideal MR/IJ arithmetic at specified states. Operating-characteristic estimates require the separate integration over the discovery and clinical coefficients.
