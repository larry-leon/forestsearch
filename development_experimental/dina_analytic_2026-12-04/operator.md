### Conditional Gaussian DINA and clinical coefficients

For each gap, fix the 400 subjects' covariates, treatment assignments and two validation folds to replicate 1 of the completed campaign at that gap. The DINA fitting seeds in gap order were 1000011, 1000021 and 1000031. Each result below integrates over fresh Gaussian outcomes conditional on its specified design. The 10,000-trial campaign at each gap also varied assignments and folds.

Let $v_i=(1,X_{1i},X_{2i})^T$. For validation fold $I$ and training fold $J$, fit the native logistic model of $A$ on $v$ in $J$. Its predicted probabilities on $I$ are clipped to $[10^{-8},1-10^{-8}]$. The propensity is fixed once the design and folds are specified. The native Gaussian marginal outcome model in $J$ supplies the validation offset $V_I H_JY_J$, where $H_J=(V_J^T V_J)^{-1}V_J^T$. Set $Z_I=\operatorname{diag}(A_I-\hat p_I)V_I$. The Gaussian second-stage regression uses the residualized treatment design with no additional intercept. Its coefficient vector is

$$
 b_I=(Z_I^T Z_I)^{-1}Z_I^T\{Y_I-V_I H_JY_J\}.
$$

Average the two fold coefficients with equal weight. This gives a three-row linear map $L$ from the 400 outcomes to $b$. The formula retains the training outcomes' contributions through the fitted offset. It requires full-rank fold designs, verified for all three conditioning patterns. Define the four clinical stratum contrasts $d_s$ by assigning each subject in stratum $s$ weight $(2A_i-1)2/n_s$, with weight zero elsewhere. Stacking their four rows beneath $L$ gives $T$. With $\mu_i=A_i\gamma_s$ and independent errors of variance 100,

$$
 (b_0,b_1,b_2,d_{11},d_{10},d_{01},d_{00})^T = TY
 \sim N_7(T\mu,100TT^T).
$$

The conditional coefficient means $(b_0,b_1,b_2)$ are $(0.9640,1.2683,5.6203)$, $(0.8340,2.2981,2.7430)$ and $(1.0042,5.1793,1.9608)$ for $k=-1,0,+1$. The conditional means of $d_s$ equal their specified stratum effects. Complete subject weights, means and covariance matrices are in `inputs/design.csv`, `inputs/means.csv` and `inputs/covariance.csv`.

### Native DINA rule family

The inclusive size floor of 60 retains 22 ordered rules covering seven distinct memberships. Eight rules describe the full cohort. The native enumeration searches single cuts first, then conjunctions on distinct variables. Right cuts include equality. For rule $H$, let $w_{Hs}=n_s 1(s\subset H)/n_H$. Discovery requires $\sum_s w_{Hs}v_s^Tb\ge0$. The observed winner is the first surviving rule attaining the highest clinical $\sum_s w_{Hs}d_s\ge0$. An empty admitted family yields no selection. The native MR family includes all observed discovery-qualified rules, including those with an observed negative clinical contrast. Each perturbation reapplies the clinical floor and ranking within that realized family. The complement follows the selected membership. A full-cohort selection has an empty complement. `inputs/family.csv` gives every rule in native order.

### Fitted clinical covariance from cell statistics

For a nonempty reporting set $H$, the native leverage-adjusted influence of subject $i$ in arm $a$ is

$$
 B_{iH}=1(i\in H)\,(2a-1)
         \frac{Y_i-\bar Y_{Ha}}{n_{Ha}-1}.
$$

The denominator follows from arm leverage $1/n_{Ha}$. For sets $H,K$, the fitted covariance $\sum_i B_{iH}B_{iK}$ is the sum over arms and strata in their intersection of

$$
 \frac{SS_{sa}+n_{sa}(\bar Y_{sa}-\bar Y_{Ha})(\bar Y_{sa}-\bar Y_{Ka})}
 {(n_{Ha}-1)(n_{Ka}-1)},
 \qquad
 SS_{sa}=\sum_{i\in(s,a)}(Y_i-\bar Y_{sa})^2.
$$

This covers overlapping rules and induced complements, including identical columns for duplicate memberships. Empty complements have missing coefficients and influences. The seven Gaussian coefficients determine the observed gates and ranking. The fitted clinical covariance also depends on cell means and within-cell sums of squares. Given the fixed design, the outcome weights are constant within each stratum, arm and fold cell. Its sample mean has variance $100/n$ and its independent within-cell sum of squares has distribution $100\chi^2_{n-1}$. Independent cells can therefore reproduce both the coefficients and the random fitted covariance for the same realized outcomes.

### Integration of the fitted unadjusted bound

The wrapper's `Naive unadjusted` row uses $\widehat\beta_H-\Phi^{-1}(0.95)\|B_H\|$ for `lower_95` on the original MD scale. This one-sided normal limit uses the fitted, leverage-adjusted clinical influence norm. The six selected and complement endpoints reconstructed from the original replicate-1 cell statistics agreed with the saved native bounds within $1.8\times10^{-14}$.

Conditional on the chosen design, integrate 16 independent stratum-arm-fold means. Balanced arms in every subgroup give a common denominator $(n_H/2-1)^2$ in its fitted variance. The four independent residual sums of squares within the fold cells of each stratum can therefore be pooled into $100\chi^2_{n_s-4}$, independently over strata and of the means. One standardized Gaussian direction shifts every treated outcome by $T/2$ and every control outcome by $-T/2$. Clinical MDs then increase by $T$, their fitted SEs stay constant, and each discovery score increases linearly with positive slope on the three fixed designs. Sorting the clinical intercepts in native tie order and intersecting the discovery and clinical half-lines gives disjoint winner intervals in $T$. Normal probabilities over each interval, clipped at the target's lower-coverage boundary, integrate selection and coverage over this direction exactly.

The remaining 15 Gaussian and four chi-square coordinates were integrated in `fitted_ordinary.py` with eight independent scrambled Sobol rules at $2^{14},2^{15},2^{16},2^{17}$ nested nodes per scramble. The conditional coverage and lower distance use available targets, while availability uses all probability mass. The largest final scramble SE for coverage was 0.0026 percentage points; doubling from the preceding resolution changed coverage by at most 0.0009 percentage points. Full estimates and paired resolution errors appear in `results/fitted_ordinary.csv`.

### Operator checks

On all three original replicate-1 outcomes, the linear map recovered native DINA coefficients within $1.1\times10^{-14}$. Six deterministic response probes on the same designs agreed within $3.4\times10^{-15}$. Candidate order, discovery membership and selected subject identity matched the native analysis. The selected sizes were 80, 60 and 60, respectively, and the clinical estimates also matched the saved campaign records. For each gap, the 1,296 finite entries of the subgroup-and-complement influence Gram matrix agreed with native subject-level calculations within $2.7\times10^{-15}$. The empty-complement entries reproduced the native missingness pattern.

An additional response probe retained 17 discovery-qualified rules, including three with negative clinical MD. The observed clinical gate admitted 14 and selected the 100-subject subgroup. A second probe closed the discovery gate completely and returned no subgroup. These probes use prescribed responses on the same fixed design. Results are in `results/operator_checks.csv` and `results/operator_gate_checks.csv`.

The native reference paths are `R/dina.R`, `R/dina_subgroup.R`, `R/forestsearch_helpers.R`, `R/fs_mr_inference_methods.R` and `R/consistency_resample.R`. The conditional construction and independent checks are in `operator.R` and `check_operator.R`.
