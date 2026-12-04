### The remaining GRF gate term

Let $v_i=2A_i-1$. On the adverse continuous path the native causal forest receives $U_i=-Y_i$ and the known propensity $1/2$. If $m_i$ is its out-of-bag outcome regression on the original $Y$ scale, subtracting the two native policy action scores gives $2v_i(Y_i-m_i)$. The fitted CATE cancels algebraically. For a size-qualified candidate $H$, define the row $r_{Hi}=2v_i1(i\in H)/n_H$. Exact balance gives the clinical contrast $c_H=r_HY$. The discovery score and the global gate are

$$
 g_H=c_H-r_Hm(Y),\qquad \max_H g_H\ge0 .
$$

When the gate opens, clinical ranking includes every native size-qualified candidate meeting the nonnegative clinical floor. Every stratum-constant prediction has zero contribution to $r_Hm$. The residual term is the within-stratum arm contrast of the subject-specific out-of-bag predictions, $r_H\{m(Y)-\bar m_{s(i)}(Y)\}$.

Stack all candidate rows in $R$, hold the design and forest seed fixed, and put $K=\operatorname{Cov}(Y,m(Y))$, $V_m=\operatorname{Var}(m(Y))$, $\Sigma=100I$. The exact joint second-moment identities are

$$
 E g=R(\mu-E m),\quad
 \operatorname{Cov}(c,g)=R(\Sigma-K)R^T,\quad
 \operatorname{Var}(g)=R(\Sigma-K-K^T+V_m)R^T .
$$

For a realized collection of honest tree partitions the prediction is $m=M(Y)Y$, with the out-of-bag forest weight matrix $M$. On a partition-selection region, $R(I-M)Y$ is linear, but $Y$ restricted to that region has a truncated law. A single observed kernel cannot supply the unconditional joint gate law. In particular, $K$, $V_m$ and the probability of crossing a zero gate depend on the adaptive outcome-regression forest across outcomes.

On the original $k=0$, replicate-1 design, the identity reproduced all eight native GRF rule scores within $8.9\times10^{-16}$. For $g_1$, clinical MD was 4.0822, the out-of-bag term was $-0.1537$, and discovery was 4.2359. A deterministic response perturbation with zero total in every stratum/arm/fold cell preserved the seven DINA and clinical coefficients within $4.5\times10^{-16}$. With the same forest seed, the largest entrywise change in the kernel was 0.00465 and the largest change in a discovery score was 0.00574. The two responses both opened the gate. This tests the score decomposition, while the **joint law of the adaptive out-of-bag remainder**, or an error bound valid near the global threshold, is still needed for GRF operating characteristics. Supporting files are `check_grf_gate.R` and `results/grf_gate_fixture.csv`.
