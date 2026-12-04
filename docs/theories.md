# Candidate test theories for tangent-based derivative estimators

A good test case needs: (i) exact or reliable reference values, to separate bias from noise; (ii) compact variables, so negative curvature appears; (iii) topology or other slow modes; (iv) low cost.

Labels: **[std]** standard result; **[derived]** derived in our discussion, check before relying on it; **[notes]** from your earlier notes.

---

## 0. Free field (stage 0)

- $S=\tfrac12 z^{\top}Kz$. Everything is Gaussian and exact. **[std]**
- Linear source $\Delta O=v^{\top}z$: the Langevin tangent tends to $K^{-1}v$, deterministic, so zero path variance. Quadratic source (mass shift): the tangent is random but all moments are exact.
- No negative curvature. Use it to validate the code and the cost accounting.

---

## 1. 2D U(1) pure gauge (main case)

**Setup.** Links $\theta_\ell\in(-\pi,\pi]$, plaquette angles $\theta_P=(B\theta)_P$ with $B$ the $\pm1$ incidence matrix (links → plaquettes). $S=\beta\sum_P(1-\cos\theta_P)$. Torus with $N_P$ plaquettes, $N_P$ sites, $2N_P$ links.

**Exact results [std].** Character expansion $e^{\beta\cos\phi}=\sum_n I_n(\beta)\,e^{in\phi}$; write $u=I_1/I_0$, $u'=1-u/\beta-u^2$.

- Torus: $Z\propto\sum_n I_n(\beta)^{N_P}$.
- Open boundary conditions or infinite volume: after gauge fixing, the plaquette angles are independent, each with density $\propto e^{\beta\cos\phi}$. So the infinite-volume formulas are exact at finite size with open BCs.

| observable $g$ | infinite volume / open BCs | torus |
|---|---|---|
| $\cos\theta_P$ | $u$ | $N_P^{-1}\,\partial_\beta\ln\sum_n I_n^{N_P}$ |
| $\partial_\beta\langle\cos\theta_P\rangle$ (specific heat per plaquette) | $u'$ | $N_P^{-1}\,\partial_\beta^2\ln Z$ |
| Wilson loop $W$, area $A$ | $u^A=e^{-\sigma A}$, $\sigma=-\ln u$ | $\sum_n I_n^{N_P-A}I_{n+1}^{A}\,/\sum_n I_n^{N_P}$ |
| $\partial_\beta\langle W\rangle$ | $A\,u^{A-1}u'$ | derivative of the above |
| $\langle\cos\theta_P\cos\theta_{P'}\rangle_c$, $P\neq P'$ | $0$ | $\sum_n I_n^{N_P-2}(I_n')^2/\sum_n I_n^{N_P}-\langle\cos\theta_P\rangle^2$ |
| $\chi_t=\langle Q^2\rangle/N_P$ | $\frac{1}{4\pi^2}\langle\phi^2\rangle_{e^{\beta\cos\phi}}\approx\frac{1}{4\pi^2\beta}$ at large $\beta$ | $-N_P^{-1}\,\partial_\theta^2\ln Z(\theta)\big|_0$ |

- Plaquette correlator on the torus: independent of distance and exponentially small in $N_P$ (only the $n\neq0$ terms contribute). An almost exact null test.
- Topological charge (geometric): $Q=\frac{1}{2\pi}\sum_P[\theta_P]$, $[\cdot]\in(-\pi,\pi]$. With a $\theta$-term, $Z(\theta)=\sum_n c_n(\theta)^{N_P}$, $c_n(\theta)=\frac{1}{2\pi}\int_{-\pi}^{\pi}d\phi\,e^{\beta\cos\phi-i(n-\theta/2\pi)\phi}$.
- Noise scale of the usual estimator: $\mathrm{Var}\big(\sum_P\cos\theta_P\big)=N_P\,u'$ (infinite volume).

**Structure relevant for the tangent [derived].**

- $\nabla S=B^{\top}(\beta\sin\theta_P)$ and $H=B^{\top}DB$, $D=\mathrm{diag}(\beta\cos\theta_P)$. Exact at every configuration, because $S$ depends on $\theta$ only through the linear map $B\theta$.
- $\ker B$ = $(N_P-1)$ gauge directions + 2 holonomies (torus), so $H$ has $N_P+1$ exact zero modes everywhere.
- $\beta$-source: $\nabla\Delta O=-B^{\top}\sin\theta_P=-\nabla S/\beta\in\mathrm{range}(B^{\top})$. With $\zeta_0=0$ and shared noise, $\zeta$ stays in $\mathrm{range}(B^{\top})$: no gauge or holonomy component. Monitor round-off.
- Plaquette tangent $\eta=B\zeta$, with $BB^{\top}=-\Delta_{\rm dual}$ (4 on the diagonal, $-1$ for plaquettes sharing a link):

$$\text{Langevin: }\ \dot\eta=\Delta_{\rm dual}\big(D\eta+\sin\theta_P\big),\qquad \text{HMC: }\ \ddot\eta=\Delta_{\rm dual}\big(D\eta+\sin\theta_P\big).$$

  Reading: the tangent diffuses on the dual lattice with local coefficient $\beta\cos\theta_P$. Where $\cos\theta_P<0$ this is local anti-diffusion: the instability is local.

**Topology and curvature.**

- Negative curvature $\iff|\theta_P|>\pi/2$. $Q$ changes only when some $\theta_P$ crosses $\pm\pi$.
- Weight at $\theta_P=\pi$ relative to $0$: $e^{-2\beta}$, so topology changes become rare at large $\beta$ (rough estimate).

**Limits.** No propagating degrees of freedom, no mass gap, no glueballs; plaquettes independent in infinite volume. Good for bias checks and the instability map; for signal-to-noise only Wilson loops are interesting.

---

## 2. 2D SU(N), especially SU(2)

**Setup.** $S=\beta\sum_P\big(1-\tfrac1N\mathrm{Re\,Tr}\,U_P\big)$.

**Exact results [std]** (character expansion $e^{-S_P(U)}=\sum_r c_r(\beta)\,\chi_r(U)$, $d_r$ = dimension):

- Open BCs / infinite volume: plaquettes independent; Wilson loop in representation $r$: $\big(c_r/(d_r c_0)\big)^{A}$.
- Torus: $Z=\sum_r (c_r/d_r)^{N_P}$.
- SU(2), weight $e^{(\beta/2)\mathrm{Tr}\,U_P}$: $c_j/d_j=2I_{2j+1}(\beta)/\beta$; $\langle\tfrac12\mathrm{Tr}\,U_P\rangle=I_2(\beta)/I_1(\beta)$; fundamental Wilson loop $(I_2/I_1)^{A}$; torus $Z=\sum_j\big(2I_{2j+1}(\beta)/\beta\big)^{N_P}$.
- General U(N)/SU(N): one-plaquette integrals as Toeplitz determinants of Bessel functions (U(N)), a sum of such determinants for SU(N). Large $N$: third-order Gross–Witten–Wadia transition.

**Why it is useful.**

- No topology: $\pi_1(\mathrm{SU}(N))$ is trivial, so there are no 2D instantons with periodic BCs (twisted BCs give $Z_N$ flux sectors). But the variables are compact, so negative curvature exists. **This separates "negative curvature" from "topology change"**, which coincide in U(1).
- Single-plaquette curvature **[derived]**: for SU(2), $U=\cos\alpha+i\,\hat n\cdot\vec\sigma\sin\alpha$, the Hessian of $S_P=\beta(1-\cos\alpha)$ on $S^3$ is $\beta\cos\alpha\times$ metric (all three directions). Negative for $\alpha>\pi/2$, as in U(1).
- Non-abelian gauge directions **[derived]**: with $G_a$ the gauge vectors, $H\,G_a=-(\nabla G_a)^{\top}\nabla S$, which vanishes only at stationary points. The tangent can acquire gauge components: invisible for gauge-invariant $g$, but project them out.

**Cost and implementation.** Group-valued links, Lie-algebra momenta, exponential-map integrators; the tangent lives in the Lie algebra. A few times U(1), and more bookkeeping.

---

## 3. 2D CP$^{N-1}$

**Setup.** $z_x\in\mathbb C^N$, $\bar z_xz_x=1$; auxiliary U(1) links $\lambda_{x,\mu}$.
$S=-N\beta\sum_{x,\mu}\big(\bar z_{x+\mu}\lambda_{x,\mu}z_x+\text{c.c.}\big)$ (conventions vary). Gauge-invariant field $P_x=z_x\bar z_x$.

**Physics [std].** Asymptotically free ($\xi$ grows exponentially in $\beta$), dynamical mass gap, confinement of the $z$ quanta, $\theta$-vacua and instantons. $N=2$ is the O(3) $\sigma$-model.

**Reference results [std].** No closed form at finite $\beta$ and $N$.

- Large $N$: saddle point and $1/N$ expansion; $\chi_t\,\xi^2=\frac{1}{2\pi N}+O(1/N^2)$ (Campostrini–Rossi).
- $N=2$: O(3) is integrable; mass gap $m/\Lambda_{\overline{\rm MS}}=8/e$ (Hasenfratz–Maggiore–Niedermayer). $\chi_t$ does not have a continuum limit (small instantons).
- Otherwise: published high-precision Monte Carlo data ($\xi$, $\chi_t$ continuum limits) as references.

**Observables.**

- $G(x)=\langle\mathrm{Tr}\,P_xP_0\rangle-1/N$: decays like $e^{-m|x|}$ with $O(1)$ noise, so noise/signal $\sim e^{m|x|}$. The closest analogue of the $\phi^4$ correlators and of glueballs.
- Second-moment $\xi$, energy density, $\chi_t$, and their $\beta$-derivatives.

**Topology and curvature.**

- $Q$ from the plaquettes of $\lambda$, as in U(1).
- Severe topological freezing: $\tau_Q$ grows much faster than other autocorrelation times as $\xi$ grows, and faster at larger $N$. A standard benchmark for anti-freezing algorithms.
- Compact variables ($S^{2N-1}\times$U(1)): negative curvature from both $z$ and $\lambda$. Gauge zero modes only at stationary points (as in SU(N)); the $|z|=1$ constraint must be respected by the tangent.

**Cost.** $O(N)$ per site, roughly $N\times$ U(1). Hessian-vector products by automatic differentiation are fine.

---

## 4. Fermions

**Why.** QCD needs them, and they change the curvature landscape.

**2D Schwinger model (2D QED) [std].**

- $S_{\rm eff}=S_g[\theta]-N_f\log\det D[\theta]$, Wilson or staggered fermions (one staggered field = 2 flavours in 2D). Lattice coupling $\beta=1/(e^2a^2)$.
- Continuum, massless: boson mass $m=e\sqrt{N_f/\pi}$; $N_f=1$ condensate $\langle\bar\psi\psi\rangle=-\frac{e^{\gamma}}{2\pi^{3/2}}\,e\approx-0.160\,e$.
- No exact lattice results at finite $a$ and $m$: compare with HMC reference data.
- Index theorem: $\det D\propto m^{|Q|}$ at small $m$, so $Q\neq0$ sectors are suppressed and tunnelling passes through $\det D\approx0$.

**2D Gross–Neveu.** Four-fermion model with an auxiliary field $\sigma$, solvable at large $N$, no gauge field. A lighter option for fermion effects alone.

**What fermions do to the tangent.**

- Force: needs $D^{-1}$ (conjugate gradient), e.g. via pseudofermions $\phi^\dagger(D^\dagger D)^{-1}\phi$.
- Hessian-vector product: about two extra inversions per step, so $c$ grows (estimate; measure).
- Curvature: terms $\sim\mathrm{Tr}\big(D^{-1}\partial D\,D^{-1}\partial D\big)$ become large near small Dirac eigenvalues ($\propto1/\lambda_{\min}^2$). At a topology change with $m\to0$, $\log\det D\to-\infty$: steep walls. **A candidate source of tangent spikes beyond gauge negative curvature.**
- Sources: $\partial_\beta$ keeps the gauge source. $\partial_m$ gives $\Delta O\propto\mathrm{Tr}\,D^{-1}$: nonlocal, needs stochastic trace estimation (a noisy source) and more inversions for $\nabla\Delta O$.
- **[notes]** Catumba–Ramos (arXiv:2502.15570) list obstacles for gauge theories/QCD: Hessian not positive definite for compact variables, real source required / non-real terms in QCD, no exact accept/reject.

**Verdict.** Last stage. Schwinger $N_f=2$ is natural once U(1) is clean: same gauge field, plus the determinant.

---

## 5. Higher dimensions (orientation only)

- 3D SU(2)/SU(3): glueballs and string tension; numerical references only.
- 4D SU(3): the target ($\chi_t$, glueballs, gradient-flow scales); topological freezing; no exact results.

---

## Comparison

| theory | exact reference | topology | negative curvature | cost (U(1) = 1) | what it tests |
|---|---|---|---|---|---|
| free field | everything | none | none | < 1 | code, cost accounting |
| **2D U(1)** | $Z$, $W$, $\chi_t$, correlators | yes, $Q\in\mathbb Z$ | $\lvert\theta_P\rvert>\pi/2$, tied to topology | 1 | main instability map |
| 2D SU(2) | $Z$, $W$ | none (periodic BCs) | $\alpha_P>\pi/2$ | a few | curvature without topology; non-abelian gauge modes |
| 2D CP$^{N-1}$ | large $N$; $N=2$ via O(3) | yes, severe freezing | yes | $\sim N$ | correlators with a mass gap; freezing |
| 2D Schwinger | continuum only | yes + zero modes | yes + determinant walls | much larger (inversions) | fermion effects |
| 4D SU(3) | none | yes | yes | target | n/a |

## Suggested order

Free field → **2D U(1)** → 2D SU(2) → then CP$^{N-1}$ (if the question is freezing and correlators) or Schwinger (if the question is fermion determinants).

## References to check

- Migdal (1975); Gross–Witten (1980); Wadia (1980): 2D lattice gauge theory, character expansion, large-$N$ transition.
- Campostrini–Rossi (1991): $1/N$ expansion of $\chi_t$ in CP$^{N-1}$.
- Hasenfratz–Maggiore–Niedermayer (1990): exact O($N$) mass gap.
- Schwinger (1962); Coleman (1976): Schwinger model.
- Catumba–Ramos, arXiv:2502.15570 (from your notes).