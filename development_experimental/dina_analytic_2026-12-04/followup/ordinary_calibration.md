# Calibrated ordinary in the specified Gaussian reference

For fixed observed clinical coordinates \(x\) and realized ordered family \(F\), let \(a_j\) be the clinical loading of row \(j\) and let \(b_{tj}\) be its loading for reporting target \(t\). All loadings use the same orthonormal Gaussian coordinates. On the selected subgroup \(b_{tj}=a_j\). On its complement, use the corresponding complement loading or mark the coordinate unavailable. The selected row \(h=s_F(x)\) maximizes the clinical coordinate among qualifying rows and meets the clinical floor. Exact ties retain the first native row. An empty eligible family has no winner. Discovery qualification changes between outer sampling states. Throughout the calculation below the family's discovery decision is fixed.

For an independent \(V\sim N(0,I)\), put \(J=s_F(y+AV)\), and define \(U_t(y)\) to require a selected child with available reporting coordinate and an available reporting coordinate of the parent-selected row \(j=s_F(y)\). For an admitted parent, write

\[
 B_t(y,j) =
 E\{b_{tJ}^{\mathsf T} V\mid U_t(y)\}+
 E\{b_{tj}^{\mathsf T} V\mid U_t(y)\}.
\]

Both increments start at the immediate parent. The same target-specific conditioning event and denominator apply to both terms. To evaluate them, use winning-region probabilities \(p_l\) and unnormalized first moments \(m_l=E[V\mathbf{1}\{J=l\}]\). Sum \(b_{tl}^{\mathsf T}m_l\) and \(b_{tj}^{\mathsf T}m_l\) over usable rows and divide each sum by \(\sum_l p_l\) on those rows. The established region routine reduces the ranking span by SVD, analytically integrates one direction on the upper envelope of the score lines and integrates the remaining projected coordinates with scrambled Sobol points. The parent corrections need only probabilities and first moments. The observed MR-IJ normal calculation continues to use the region second moments.

At a calibration parent \(Y=x+AZ\), \(Z\sim N(0,I)\), the ordinary-studentized root is

\[
 T_t(x,Z) =
 \frac{b_{tj}^{\mathsf T}Z-B_t(Y,j)}{\|b_{tj}\|},
 \qquad j=s_F(Y).
\]

The increment is the difference between the parent and original reporting coordinates of *that same* \(j\). Define \(G_t\) by a returned parent identity, finite reporting coordinate, positive usable-child mass and a finite positive ordinary scale. The ideal root quantile is \(q_t=\inf\{z:P(T_t\le z\mid G_t)\ge 0.95\}\). With an available observed estimate the lower limit is \(x_{th}-B_t(x,h)-\|b_{th}\|q_t\). The observed and parent target-specific denominators need not agree.

## Numerical reuse and validation

Write \(x=A\xi\) using the minimum-norm inverse in the supplied latent basis. With anchor \(\alpha\) on a grid of spacing two, generate proposal displacements \(D=1.5\,\Phi^{-1}(u)\) using scrambled Sobol points and evaluate parent corrections at \(A(\alpha+D)\). At a state \(\xi\) in the same grid cell the original perturbation is \(Z=D-(\xi-\alpha)\). Its density relative to the proposal is proportional to

\[
 w(D;\xi,\alpha)=
 \exp\!\left[D^{\mathsf T}(\xi-\alpha)
       -\tfrac12(1-1/1.5^2)\|D\|^2\right].
\]

The omitted factor depends only on the state and cancels on normalization. The implementation uses the weighted conditional CDF over finite parent roots and inverts it at 0.95. The observation-specific perturbation and the likelihood change together. At a state outside the loading span the code retains its exact clinical mean and centers the proposal directly there. The validation also uses direct, unit-variance, independently scrambled proposals centered at specific observed states.

The weighted finite-root mass and \((\sum w)^2/\sum w^2\) on that event describe numerical support. A scrambled numerical integration point has no native subject dimension and does not enter the practical finite-bank variance subtraction. Dispersion of roots has no interpretation as a Monte Carlo standard error for an endpoint. Resolution comparisons use the actual quantiles and endpoints.

For a singleton with clinical floor \(f\) and unit ordinary scale, write \(a=x-f\) and \(\lambda(a)=\phi(a)/\Phi(a)\). Each correction is \(\lambda(a)\), so the admitted parent's root is \(Z-2\lambda(a+Z)\), increasing in \(Z\). Its conditional 0.95 quantile evaluates that expression at \(\Phi^{-1}\{1-0.05\Phi(a)\}\). For two unrestricted independent unit Gaussian candidates tied at the origin, the parent correction is \(\sqrt{2}\phi(v)\) with \(v=|Z_1-Z_2|/\sqrt{2}\). Their maximum is conditionally Gaussian with mean \(v/\sqrt{2}\) and variance \(1/2\). Integrating this conditional CDF over the half-normal \(v\) gives an independent quantile benchmark.

The native comparison uses the original 21-candidate DINA ledger and the archived 40-parent, 32-child projected multiplier increments. The test reconstructs each winner, each usable count, both MR terms, and each available ordinary root directly. It includes whole-population and absent winners. Reference and computed missingness must match exactly.
