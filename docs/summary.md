# Tangent estimators for action derivatives: working summary

*Notation and concepts as in our discussion. Draft, to be edited.*

## Notation

| symbol | meaning |
|---|---|
| $z$ | field variables (U(1): link angles $\theta_\ell$) |
| $p\propto e^{-S}$, $\langle\cdot\rangle$ | target distribution and its average |
| $g$ | observable whose derivative we want |
| $\Delta O$ | source: operator added to the action, centred, $\langle\Delta O\rangle=0$ |
| $\mathcal T f=\nabla\!\cdot f-\nabla S\cdot f$ | Stein operator |
| $R_f=\Delta O+\mathcal T f$ | residual of the vector field $f$ |
| $L=\nabla\!\cdot\nabla-\nabla S\cdot\nabla$ | Langevin generator; $P^\tau=e^{\tau L}$, $(P^\tau h)(z)=\mathbb E_z[h(Z_\tau)]$ |
| $H=\nabla\nabla^{\top}S$ | Hessian of the action |
| $\zeta_\tau$ | tangent: separation of the twin walkers per unit $\lambda$ |

---

## 1. Problem statement

We want the derivative of $\langle g\rangle$ with respect to a parameter of the action. Write the change of parameter as a deformation

$$S_\lambda=S-\lambda\,\Delta O,\qquad \partial_\lambda\langle g\rangle_\lambda\big|_{\lambda=0}=\langle g\,\Delta O\rangle .$$

The right-hand side is exact but noisy. Goal: an estimator with the same mean and a much smaller variance at comparable cost, built from the response of the Monte Carlo dynamics (the tangent). Then understand when the tangent stays stable (Hessian instabilities), as a step from toy models towards gauge theories and QCD.

---

## 2. The usual way (example: 2D U(1))

Action $S=\beta\sum_P(1-\cos\theta_P)$, with $\theta_P$ the oriented sum of the four link angles of plaquette $P$.

**Derivative inside the path integral.**

$$\partial_\beta\langle g\rangle=-\langle g\,\partial_\beta S\rangle+\langle g\rangle\langle\partial_\beta S\rangle=\langle g\,\Delta O\rangle,\qquad \Delta O=\sum_P\cos\theta_P-\Big\langle\sum_P\cos\theta_P\Big\rangle .$$

This is the deformation above with $\lambda=\delta\beta$ (up to a constant in the action).

**Estimator.** $\widehat{\partial_\beta\langle g\rangle}=\frac1N\sum_i(g_i-\bar g)(O_i-\bar O)$, $O=\sum_P\cos\theta_P$, errors by jackknife.

**Where the noise comes from.** For a local $g$ (e.g. a Wilson loop), after subtracting $\langle g\rangle$:

$$\mathrm{Var}\big[(g-\langle g\rangle)\,\Delta O\big]\approx\mathrm{Var}(g)\,\mathrm{Var}(\Delta O),\qquad \mathrm{Var}(\Delta O)=N_P\,u'(\beta),$$

with $u=I_1(\beta)/I_0(\beta)$, $u'=1-u/\beta-u^2$ (exact in infinite volume, where plaquettes are independent).

- Only plaquettes near $g$ contribute to the signal. All $N_P$ plaquettes contribute to the noise. Relative error per configuration $\propto\sqrt{N_P}$.
- Wilson loop $g=\mathrm{Re}\,W(A)$: signal $A\,u^{A-1}u'$, $\mathrm{Var}(g)\approx\tfrac12$, so the relative error is $\sim\sqrt{N_P}\,e^{\sigma A}/A$ with $\sigma=-\ln u$: a volume factor times the area-law factor.
- Finite differences between two ensembles at $\beta\pm\delta\beta$ are worse: the error grows like $1/\delta\beta$.

---

## 3. Improved setting: deform with the operator that $\beta$ multiplies

Source $\Delta O=\sum_P\cos\theta_P-\langle\cdot\rangle$, so $S_\lambda=S-\lambda\,\Delta O$ is the action at $\beta+\lambda$ (+ const).

*Remark.* Here $\Delta O=-S/\beta+\text{const}$, so $S_\lambda=(1+\lambda/\beta)\,S+\text{const}$ and $\nabla\Delta O=-\nabla S/\beta$. The source force is the gauge force itself, spread over the whole lattice.

### 3.1 Change of variables

Take a map $T_\lambda(z)=z+\lambda f(z)$, with $f$ any smooth (periodic) vector field. Substituting $z\to T_\lambda(z)$ in $\langle g\rangle_\lambda$:

$$\langle g\rangle_\lambda=\frac{\big\langle (g\circ T_\lambda)\,w_\lambda\big\rangle}{\langle w_\lambda\rangle},\qquad w_\lambda=\exp\Big\{-S_\lambda(T_\lambda z)+S(z)+\log\big|\det\partial T_\lambda(z)\big|\Big\}.$$

Exact for any $f$: move first, then reweight.

### 3.2 First order

$S_\lambda(T_\lambda z)-S(z)=\lambda\,(\nabla S\cdot f-\Delta O)+O(\lambda^2)$ and $\log|\det\partial T_\lambda|=\lambda\,\nabla\!\cdot f+O(\lambda^2)$, so

$$\log w_\lambda=\lambda\,R_f+O(\lambda^2),\qquad R_f=\Delta O+\mathcal T f .$$

### 3.3 Differentiate at $\lambda=0$

$$\boxed{\;\partial_\lambda\langle g\rangle=\underbrace{\langle\nabla g\cdot f\rangle}_{\text{move}}+\underbrace{\langle g\,R_f\rangle}_{\text{remaining reweighting}}\;}$$

using $\langle R_f\rangle=0$ ($\Delta O$ centred, $\langle\mathcal T f\rangle=0$ by integration by parts). Exact for any $f$; the choice of $f$ only affects the variance.

*Control-variate reading.* $\partial_\lambda\langle g\rangle=\langle g\,\Delta O\rangle+\langle\nabla g\cdot f+g\,\mathcal T f\rangle$, where the second term has zero mean (Stein identity). $f=0$ gives back the usual estimator.

---

## 4. Zero-variance (perfect-flow) solution

### 4.1 Ideal

$$R_f=0\iff\mathcal T f=-\Delta O\qquad\text{(Stein–Poisson)}.$$

Then $w_\lambda=1+O(\lambda^2)$: the move alone carries $p$ onto $p_\lambda$, and $\partial_\lambda\langle g\rangle=\langle\nabla g\cdot f\rangle$.

- "Zero variance" refers to the weights. What remains is $\mathrm{Var}(\nabla g\cdot f)$, which only probes $f$ near the support of $g$ (expected $O(1)$ in $V$ for local $g$; to check).
- The solution is not unique: $f+k$ with $\nabla\!\cdot(p\,k)=0$ gives the same mean and a different variance.

### 4.2 Gradient solution = Poisson equation

For $f=\nabla\varphi$, $\mathcal T\nabla\varphi=L\varphi$, so Stein–Poisson becomes

$$L\varphi=-\Delta O,\qquad \varphi=\int_0^\infty P^\tau\Delta O\,d\tau ,$$

which converges because $\langle\Delta O\rangle=0$ and $L$ has a spectral gap. The gradient solution is unique and has minimal $L^2(p)$ norm.

### 4.3 Time truncation

$$\varphi_T=\int_0^T P^\tau\Delta O\,d\tau,\qquad f_T=\nabla\varphi_T .$$

From $L\varphi_T=P^T\Delta O-\Delta O$:

$$R_{f_T}=\rho_T\equiv P^T\Delta O,\qquad \rho_T(z)=\mathbb E_z\big[\Delta O(Z_T)\big],$$

the memory of the source after time $T$, with $\|\rho_T\|\le e^{-T/\tau_{\rm exp}}\|\Delta O\|$ ($\tau_{\rm exp}$ = inverse gap of $L$).

**Two ways to get $f_T$ without solving a PDE:**

- *FK / adjoint (backward):* $f_T(z)=\mathbb E_z\!\int_0^T J_\tau^{\top}\,\nabla\Delta O(Z_\tau)\,d\tau$, with $J_\tau=\partial Z_\tau/\partial Z_0$ at fixed noise.
- *Tangent / twin walkers (forward):* $f_T(z)=\mathbb E[\zeta_T\,|\,Z_T=z]$, with $\zeta_0=0$ and
  - Langevin: $\dot\zeta=-H\zeta+\nabla\Delta O$;
  - friction HMC: $\ddot\zeta+\gamma\dot\zeta+H\zeta=\nabla\Delta O$ ($\gamma=0$: HMC/HAD, momentum tangent reset at each refresh; $\gamma\to\infty$: Langevin).

  Langevin: both routes give the same $f_T$ (reversibility). HMC: same mean, but $f$ is not a gradient, so it is a different solution with a different variance.

**Why the endpoint-conditioned mean: from $\zeta_T$ to a function $f_T(z)$.**

The identity needs $f$ as a function of the point $z$ where $\nabla g$ is evaluated. The tangent $\zeta_T$ depends on the whole path, so we turn it into a function of the endpoint:

1. *Conditional expectation (tower property).* For any function $h$, $\mathbb E[h(Z_T)\,X]=\mathbb E\big[h(Z_T)\,\mathbb E[X\,|\,Z_T]\big]$. With $h=\nabla g$ and $X=\zeta_T$:
$$\mathbb E\big[\nabla g(Z_T)\cdot\zeta_T\big]=\mathbb E\Big[\nabla g(Z_T)\cdot\mathbb E[\zeta_T\,|\,Z_T]\Big].$$
2. *Definition.* $\mathbb E[\zeta_T\,|\,Z_T]$ is a function of $Z_T$; call it $f_T$:
$$f_T(z)=\mathbb E[\zeta_T\,|\,Z_T=z],$$
the average of all tangents of paths that end at $z$. No assumption is involved here.
3. *Stationarity.* If $Z_0\sim p$, then $Z_T\sim p$, so the average over the endpoint is an average over the base distribution:
$$\mathbb E\big[\nabla g(Z_T)\cdot f_T(Z_T)\big]=\int\nabla g(z)\cdot f_T(z)\,p(z)\,dz=\langle\nabla g\cdot f_T\rangle .$$

Putting the three together, $\mathbb E[\nabla g(Z_T)\cdot\zeta_T]=\langle\nabla g\cdot f_T\rangle$: the single-sample tangent has the same mean as the move term in the identity, with $f=f_T$. Stationarity is used only in step 3, to identify the weight over $z$ as $p$.

*Caveat: the gradient must be evaluated at the endpoint.* The function multiplying $\zeta_T$ may depend only on what we condition on. Using $\nabla g(Z_0)$, the gradient at the start, gives instead $\tilde f(z)=\mathbb E[\zeta_T\,|\,Z_0=z]$. The identity still holds for $\tilde f$ (it holds for any $f$), but its residual is not $P^T\Delta O$, so it is not the estimator we want.

*Not yet shown here:* that $R_{f_T}=P^T\Delta O$. The conditional-mean argument fixes the move term only; the residual is a separate calculation using how the dynamics carries $\Delta O$ forward in time.

**Estimator along the production chain** ($Z_0\sim p$, run time $T$ carrying the tangent):

$$\partial_\lambda\langle g\rangle=\mathbb E\big[\nabla g(Z_T)\cdot\zeta_T\big]+\mathbb E\big[\Delta O(Z_0)\,g(Z_T)\big],$$

where the last term equals $\langle g\,\rho_T\rangle$ for reversible dynamics.

- Exact for exact dynamics. With a finite step size there is an $O(\delta t)$ error (the tangent does not see accept/reject): extrapolate $\delta t\to0$.
- FK with an explicit $f$ is exact at any step size, provided $R_f$ is computed from that $f$.

### 4.4 Variance

**Tangent term** (law of total variance):

$$\mathrm{Var}(\nabla g\cdot\zeta_T)=\underbrace{\mathrm{Var}(\nabla g\cdot f_T)}_{\text{physics}}+\underbrace{\mathbb E\big[\nabla g^{\top}\,\mathrm{Cov}(\zeta_T\,|\,Z_T)\,\nabla g\big]}_{\text{path fluctuations of the tangent}} .$$

The second term is set by $H$ along the path. For a frozen curvature $h$:

- Langevin: decays like $e^{-ht}$ for $h>0$, grows like $e^{|h|t}$ for $h<0$;
- HMC: oscillates for $h>0$ but parametric resonance is possible; grows like $e^{\sqrt{|h|}\,t}$ for $h<0$;
- friction removes resonance; it slows the $h<0$ growth but does not remove it.

If $\gamma_2=\lim_{\tau\to\infty}\tau^{-1}\ln\mathbb E|\zeta_\tau|^2>0$, the path term grows like $e^{\gamma_2T}$. It is dominated by rare paths that linger at negative curvature (U(1): $|\theta_P|>\pi/2$, near topology changes), which gives heavy tails and untrustworthy error bars.

**Residual term:** three treatments.

| treatment | bias | added variance |
|---|---|---|
| drop it (plain HAD) | $\langle g\,\rho_T\rangle\sim e^{-T/\tau}$ | none |
| lagged product $\Delta O(Z_0)\,g(Z_T)$ | 0 | $\approx\mathrm{Var}(\Delta O)\,\mathrm{Var}(g)\propto V$ at every $T$: the covariance noise returns |
| walker average $\hat\rho_T(z)=N_w^{-1}\sum_w\Delta O(Z'^{(w)}_T)$, $Z'_0=z$ | 0 | second moment $\langle g^2\rho_T^2\rangle+\langle g^2\sigma_T^2\rangle/N_w$ |

with $\sigma_T^2(z)=\mathrm{Var}_z\,\Delta O(Z'_T)$. The first piece decays with $T$, the second grows with $T$. For the global $\beta$-source $\sigma_T^2\propto V$. **Open point:** localise the residual source near $g$, or accept $N_w\propto V$.

**Trade-off and figure of merit.** Bias and residual shrink with $T$; tangent fluctuations grow with $T$. So there is an optimal $T$. Compare at equal cost:

$$G=\frac{\mathrm{Var}_{\rm std}}{c\;\mathrm{Var}_{\rm improved}},\qquad c=\frac{\text{cost per improved measurement}}{\text{cost per standard measurement}}\quad(\text{measure it}).$$