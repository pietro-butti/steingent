# steingent: conventions (2D U(1))

**Status: frozen.** Only the project lead changes this file. Agents who need a change ask in `ledger/requests.md`.

**Language: Julia ≥ 1.11** (required by FormalSeries.jl). Indices are 1-based. The code is built on existing packages (§12).

---

## 1. Lattice

- 2D lattice $L_1\times L_2$, geometry from `Lattice.jl`: `lat = Grid{2}((L1,L2),(B1,B2))`. Volume $V=L_1L_2$.
- Boundary conditions: **periodic** in both directions (default); open as an option, flagged in metadata.
- Naming for Wilson loops: direction $\mu=1$ is "time" ($T$), direction $\mu=2$ is "space" ($R$).
- Sites are addressed as $(b,r)$, the blocked index of `Lattice.jl`. Neighbours via `up((b,r),μ,lat)` and `dw((b,r),μ,lat)`. Conversion via `point_coord` and `point_index`.
- **Link angles** $\theta_{x,\mu}\in(-\pi,\pi]$: field `θ::Field{T,2,2}`, stored as `θ.conf[b, μ, r]`.
- **Plaquette angles**: field `θP::Field{T,2,1}`, stored at the lower-left corner $x$ of the plaquette.
- Number of links $2V$, number of plaquettes $N_P=V$ (torus).

## 2. Plaquette and action

$$
\theta_P(x)=\theta_{x,1}+\theta_{x+\hat1,2}-\theta_{x+\hat2,1}-\theta_{x,2}
$$

(not reduced to $(-\pi,\pi]$, except where stated).

$$
S=\beta\sum_x\big(1-\cos\theta_P(x)\big),\qquad \beta>0 .
$$

## 3. Gradient, force, Hessian-vector product

Write $\theta_P=B\theta$, with $B$ the $\pm1$ incidence matrix of §2. Then $\nabla S=B^{\top}(\beta\sin\theta_P)$ explicitly:

$$
\frac{\partial S}{\partial\theta_{y,1}}=\beta\big[\sin\theta_P(y)-\sin\theta_P(y-\hat2)\big],\qquad
\frac{\partial S}{\partial\theta_{y,2}}=\beta\big[\sin\theta_P(y-\hat1)-\sin\theta_P(y)\big].
$$

- **Sign:** functions return $\nabla S$. The force is $F=-\nabla S$.
- **Hessian-vector product**, $H=B^{\top}\mathrm{diag}(\beta\cos\theta_P)\,B$:

$$
\eta_P=(Bv)_P,\qquad w_P=\beta\cos\theta_P\;\eta_P,\qquad Hv=B^{\top}w ,
$$

where $B^{\top}w$ uses the same pattern as $\nabla S$ with $\beta\sin\theta_P$ replaced by $w_P$.

## 4. Source (β-derivative)

$$
O=\sum_x\cos\theta_P(x),\qquad \Delta O=O-\langle O\rangle,\qquad S_\lambda=S-\lambda\,O\ \ (\text{i.e. }\beta\to\beta+\lambda,\ \text{up to a constant}).
$$

$$
\partial_\beta\langle g\rangle=\langle g\,O\rangle-\langle g\rangle\langle O\rangle,\qquad \nabla O=-\tfrac{1}{\beta}\nabla S .
$$

## 5. Observables

- **Plaquette:** $\bar P=\frac1V\sum_x\cos\theta_P(x)$.
- **Wilson loop** $R\times T$ ($T$ along $\mu=1$, $R$ along $\mu=2$), with lower-left corner $x$. By Stokes, with unreduced plaquette angles:

$$
\Phi_A(x)=\sum_{P\in A(x)}\theta_P,\qquad W(R,T)=\frac1V\sum_x\cos\Phi_A(x),\qquad A=RT .
$$

- **Gradient of a single loop:**

$$
\nabla\cos\Phi_A=-\sin\Phi_A\;B^{\top}\mathbf 1_A ,
$$

with $\mathbf 1_A$ the indicator of the plaquettes inside the loop.
- **Topological charge** (geometric), with $[\cdot]$ reducing to $(-\pi,\pi]$:

$$
Q=\frac1{2\pi}\sum_x[\theta_P(x)]\in\mathbb Z\ \ (\text{torus}),\qquad \chi_t=\frac{\langle Q^2\rangle}{V}.
$$

## 6. Dynamics: SMD convention

Following Dalla Brida and Lüscher, arXiv:1703.04396 (stochastic molecular dynamics, SMD). Unit mass and unit temperature; the coupling factor is absorbed into the time scale. For U(1), $U=e^{i\theta}$ and $\partial_tU=i\pi U$ is simply $\dot\theta=\pi$, with real momenta $\pi_{x,\mu}$ (field `π::Field{T,2,2}`) and weight $w=1$ (periodic BCs).

$$
\mathcal H=\tfrac12\sum_{x,\mu}\pi_{x,\mu}^2+S(\theta).
$$

**Elementary steps:**

$$
I_{p,h}:\ \pi\to\pi-h\,\nabla S(\theta),\qquad I_{q,h}:\ \theta\to\theta+h\,\pi .
$$

**Integrators $I_\varepsilon$:** use `IntrScheme` from `Lattice.jl` (`MolecularDynamics`), which already has the Dalla Brida–Lüscher coefficients:
- `leapfrog`: $I_{p,\varepsilon/2}\,I_{q,\varepsilon}\,I_{p,\varepsilon/2}$;
- **`omf2` (default):** $I_{p,\varepsilon r_1}\,I_{q,\varepsilon/2}\,I_{p,\varepsilon r_3}\,I_{q,\varepsilon/2}\,I_{p,\varepsilon r_1}$, with $r_1\simeq0.19318$, $r_3=1-2r_1$;
- `omf4`: the 11-step sequence of the paper (option).

**SMD cycle** (one step of size $\varepsilon$):
1. Refresh: $\pi\to c_1\pi+c_2\upsilon$, with $c_1=e^{-\gamma\varepsilon}$, $c_2=\sqrt{1-c_1^2}$, $\upsilon\sim\mathcal N(0,1)$.
2. Integrate: $(\theta,\pi)\to I_\varepsilon(\theta,\pi)$.
3. Accept/reject with probability $\min(1,e^{-\Delta\mathcal H})$; on rejection keep $\theta$ and flip $\pi\to-\pi$.

**Special cases (one family, parameter $\gamma$):**
- $\varepsilon\to0$ at fixed $\gamma$: underdamped Langevin, $d\pi=-\nabla S\,dt-\gamma\pi\,dt+\sqrt{2\gamma}\,dW$ (friction HMC).
- $\gamma\to\infty$ at fixed $\varepsilon$ ($c_1=0$): full refresh every step.
- HMC with trajectory length $\tau=n\varepsilon$: full refresh, $n$ steps of $I_\varepsilon$, then a single accept/reject.
- Large $\gamma$ with time rescaled by $\gamma$: overdamped Langevin.

**Production (B):** SMD cycle with accept/reject, or HMC; record $\gamma$, $\varepsilon$, integrator.

**Overdamped Langevin (C), kept for comparison:**

$$
\theta_{k+1}=\theta_k-\delta\,\nabla S(\theta_k)+\sqrt{2\delta}\,\xi_k .
$$

**Tangent (C).** $\zeta_\theta=\zeta_\pi=0$ at the start; the two walkers share $\upsilon$ (and $\xi$). Since $\nabla S_\lambda=\nabla S-\lambda\nabla O$, the linearised steps are

$$
I_{p,h}:\ \zeta_\pi\to\zeta_\pi-h\big(H\zeta_\theta-\nabla O\big),\qquad I_{q,h}:\ \zeta_\theta\to\zeta_\theta+h\,\zeta_\pi,\qquad \text{refresh: }\ \zeta_\pi\to c_1\,\zeta_\pi .
$$

The noise cancels in the refresh; a full refresh ($c_1=0$, HMC) resets $\zeta_\pi$ to $0$.

**Two independent implementations of the tangent (required cross-check):**
1. **Automatic (FormalSeries.jl):** run the dynamics with element type `Series{Float64,2}` and $\tilde\beta=$ `Series{Float64,2}((β,1.0))`. The first-order coefficient of $\theta$ is $\zeta_\theta$ (derivative with respect to $\beta$). The Float64 noise is added to both orders, so it is shared automatically.
2. **Explicit:** the linearised updates above, with `hvp!` and `grad_source!`.

They must agree to round-off.

**Accept/reject and the tangent (to be confirmed by the lead).** The tangent cannot see accept/reject. Default for C: run the tangent dynamics *without* accept/reject, as in the NSPT runs of the paper, and control the step-size error by extrapolating $\varepsilon\to0$. Record the acceptance that accept/reject would have given. If accept/reject is used, the decision is taken on the zeroth order only, and on rejection the full Series (value and tangent) is restored, with $\pi$ flipped.

**Angles** are wrapped to $(-\pi,\pi]$ after each update, with a function `wrap` that shifts by $2\pi k$ using the zeroth order only. The tangent is never wrapped.

**Step-size stability [derived, check].** Since $|\cos\theta_P|\le1$ and the largest eigenvalue of $BB^{\top}$ (dual Laplacian in 2D) is 8, $\|H\|\le8\beta$ at every configuration. The paper's bound $\varepsilon^2\|H\|<\kappa$, with $\kappa=4$ (leapfrog), $6.51$ (OMF2), $9.87$ (OMF4), gives for example

$$
\varepsilon<\sqrt{\kappa/(8\beta)},\qquad \text{leapfrog: }\ \varepsilon<1/\sqrt{2\beta}.
$$

**Gauge modes.** Under SMD the gauge modes of $\theta$ random-walk; this is harmless for gauge-invariant observables, and in U(1) the tangent has no gauge component (§3). No gauge damping is needed for U(1). For SU(N), see the gauge-damping field in the paper.

## 7. Cost accounting

- **Unit:** one evaluation of $\nabla S$ = 1. One OMF2 step costs 2 (the outer momentum steps merge between consecutive steps), one leapfrog step 1.
- A Hessian-vector product, an observable gradient, and a Series-valued force evaluation are timed separately and reported in force-evaluation equivalents.
- The cost ratio $c$ is always measured, never assumed.

## 8. Configuration files

- **JLD2** (via `Lattice.jl`'s `save` / `read!`), one file per configuration or one per ensemble; the layout of `conf` is `[b, μ, r]` as in §1.
- **Metadata** stored alongside: `beta`, `L1`, `L2`, `B1`, `B2`, `bc`, `algorithm`, `integrator`, `gamma`, `eps`, `n_md`, `seed`, `code_version` (git hash), `acceptance`, `n_therm`, `n_skip`.
- File name: `u1_L{L1}x{L2}_b{beta}_s{seed}_{index}.jld2`.

## 9. Statistics

- Errors by the Γ-method with **ADerrors.jl**; always report $\tau_{\rm int}$.
- Independent replicas use separate seeds (separate ensemble IDs in ADerrors).
- Every result records command, code version and seed.

## 10. API exposed by B

All functions **generic in the element type `T`**: they must run unchanged with `T = Float64` and `T = Series{Float64,2}`, and with $\beta$ of either type. No hard-coded `Float64`.

| function | returns / does |
|---|---|
| `plaquette_angles!(θP, θ, lat)` | $\theta_P$, unreduced |
| `action(θ, β, lat)` | $S$ |
| `grad_action!(g, θ, β, lat)` | $g=\nabla S$ |
| `hvp!(w, θ, v, β, lat)` | $w=Hv$ |
| `source(θ, lat)` | $O$ |
| `grad_source!(g, θ, lat)` | $g=\nabla O$ |
| `wilson_loop(θ, R, T, lat)` | $W(R,T)$, position-averaged |
| `topological_charge(θ, lat)` | $Q$ (zeroth order only for Series) |
| `wrap!(θ, lat)` | angles to $(-\pi,\pi]$, zeroth order only |
| `smd_step!(θ, π, int, γ, β, rng, lat; accept_reject)` | one SMD cycle (§6) |
| `hmc_trajectory!(θ, π, int, β, rng, lat; accept_reject)` | one HMC trajectory |

## 11. Required checks (B, before the API counts as delivered)

- `grad_action!` and `hvp!` agree with finite differences to $10^{-8}$ relative.
- `grad_action!` and `hvp!` agree with FormalSeries derivatives of `action`.
- **Gauge invariance:** $S$, $O$, $W$ and $Q$ are unchanged under a random gauge transformation $\theta_{x,\mu}\to\theta_{x,\mu}+\alpha_x-\alpha_{x+\hat\mu}$.
- $\nabla S$ is orthogonal to gauge directions; $H$ annihilates them.
- $Q$ is an integer on the torus.
- Every function in §10 runs with `T = Series{Float64,2}`.
- Plaquette from HMC agrees with the torus value $N_P^{-1}\partial_\beta\ln\sum_n I_n(\beta)^{N_P}$ within errors.

## 12. Dependencies and ownership

| package | source | licence | who may modify |
|---|---|---|---|
| `Lattice.jl` | `pietro-butti/Lattice.jl`, branch `steingent` | MIT (geometry adapted from LatticeGPU.jl: licence to confirm) | **B only**, new code in a U(1) module; the lead approves merges |
| `FormalSeries.jl` | `pietro-butti/FormalSeries.jl`, pinned commit | per-file "beer-ware" notice (A. Ramos) | nobody; requests to the lead |
| `ADerrors.jl`, `BDIO.jl` | vendored copies in `vendor/` (upstream GitLab unreachable) | to confirm | nobody |

- C's estimator code lives in `src/est/` and only *uses* `Lattice.jl` and `FormalSeries.jl`.
- Package versions are pinned in the project `Manifest.toml`.
