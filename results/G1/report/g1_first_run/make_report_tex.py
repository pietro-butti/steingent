# Builds G1_report.tex from the csv files of results/G1 (tables are generated, not typed).
# Usage: python3 -I make_report_tex.py <repo>/results/G1 G1_report.tex ; tectonic G1_report.tex
import csv, math, sys

res, out = sys.argv[1], sys.argv[2]


def read(name):
    with open(f"{res}/{name}") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        for k, v in r.items():
            if k != "est":
                r[k] = float(v)
    return rows


def fmt(v, e):
    if not (e > 0) or not math.isfinite(e):
        return f"{v:.6g}"
    d = max(0, 1 - math.floor(math.log10(e)))
    return f"{v:.{d}f}({round(e * 10 ** d)})"


def num(s):                      # minus sign in text mode
    return s.replace("-", "$-$") if s.startswith("-") else s


def pull(p, mark=True):
    s = f"${p:+.2f}$"
    return f"\\textbf{{{s}}}" if mark and abs(p) > 2 else s


ext = read("g1_extrap.csv")
points = sorted({(int(r["L"]), r["beta"]) for r in ext})


def pick(L, b, est, bT=None):
    for r in ext:
        if int(r["L"]) == L and r["beta"] == b and r["est"] == est and (bT is None or abs(r["betaT"] - bT) < 1e-9):
            return r
    raise KeyError((L, b, est, bT))


B_PLAQ = {(4, 1.0): "0.446204(99)", (4, 2.0): "0.69913(11)", (8, 1.0): "0.446344(50)", (8, 2.0): "0.697715(56)"}   # src/mc/g0/g0_table.md

# --- plaquette cross-check
rows = []
for (L, b) in points:
    r = pick(L, b, "plaq")
    rows.append(f"{L} & {b:g} & {fmt(r['val'], r['err'])} & {r['chi2']:.2f} & {r['exact']:.6f} & {pull(r['pull'])} & "
                f"{fmt(r['quad'], r['quad_err'])} & {pull(r['pull_quad'])} & {B_PLAQ[(L, b)]} \\\\")
plaq = "\n".join(rows)

# --- headline table
rows = []
for (L, b) in points:
    ex = pick(L, b, "standard")["exact"]
    cells = [f"{L}", f"{b:g}", f"{ex:.6f}"]
    for est in ("standard", "dropped", "lagged", "walker"):
        r = pick(L, b, est, None if est == "standard" else 1.0)
        cells += [fmt(r["val"], r["err"]), pull(r["pull"])]
    rows.append(" & ".join(cells) + " \\\\")
headline = "\n".join(rows)

# --- bias of dropped
hs = [0.25, 0.5, 0.75, 1.0, 1.5, 2.0]
rows = []
for (L, b) in points:
    ex = pick(L, b, "standard")["exact"]
    cells = [f"{L}", f"{b:g}"]
    for h in hs:
        r = pick(L, b, "dropped", h)
        v = 100 * (r["val"] - ex) / ex
        cells.append(("$+$" if v > 0 else "") + num(fmt(v, 100 * r["err"] / ex)))
    rows.append(" & ".join(cells) + " \\\\")
bias = "\n".join(rows)
bias_head = " & ".join(f"$\\beta T={h:g}$" for h in hs)

tex = r"""\documentclass[10pt,a4paper]{article}
\usepackage[a4paper,margin=17mm,top=16mm,bottom=18mm]{geometry}
\usepackage[T1]{fontenc}
\usepackage{lmodern,microtype}
\usepackage{amsmath,amssymb}
\usepackage{booktabs,graphicx,enumitem,caption,xcolor,float}
\usepackage[hidelinks]{hyperref}
\captionsetup{font=small,labelfont=bf,skip=4pt}
\setlist{nosep,leftmargin=1.4em,itemsep=2pt}
\setlength{\parindent}{0pt}\setlength{\parskip}{4pt}
\emergencystretch=3em
\renewcommand{\arraystretch}{1.08}
\newcommand{\eps}{\varepsilon}
\newcommand{\dd}{\mathrm{d}}
\newcommand{\code}[1]{\texttt{\small #1}}
\usepackage{titlesec}
\titleformat{\section}{\normalfont\large\bfseries}{\thesection.}{0.5em}{}
\titlespacing*{\section}{0pt}{9pt}{3pt}
\begin{document}

{\LARGE\bfseries Gate G1: tangent estimator of $\dd\langle\text{plaquette}\rangle/\dd\beta$ on 2D U(1)}\\[3pt]
{\small steingent, Agent C \;$\cdot$\; 8 December 2026 \;$\cdot$\; local branch \code{c/g1}, final commit \code{4860c31}
(runs made with code \code{2935394}) \;$\cdot$\; Julia 1.11.9, 4 cores, no GPU}

\medskip
\fbox{\parbox{\dimexpr\linewidth-2\fboxsep-2\fboxrule}{\textbf{Result.}
With the residual term kept (lagged product or walker average), the tangent estimator agrees with the exact torus
value within $2\sigma$ at all four points ($\beta=1,2$; $L=4,8$), after extrapolating the step size to zero.
Its error falls like $N^{-1/2}$. With the residual dropped, the estimator is biased low, and the bias shrinks as the
horizon $T$ grows. The explicit tangent equals the \code{Series\{Float64,2\}} tangent to round-off.
These are the three pass criteria of G1; whether the gate passes is the lead's decision.
One finding matters for G2: the second moment of the Langevin tangent already grows exponentially at $\beta=1$ and $2$.}}

\section{What was done}
\begin{itemize}
\item \textbf{Dynamics.} Overdamped Langevin with Euler--Maruyama step $\eps$ and no accept/reject,
$\theta\to\theta-\eps\,\nabla S+\sqrt{2\eps}\,\xi$. The tangent $\zeta=\partial\theta/\partial\beta$ at fixed noise follows
$\zeta\to\zeta-\eps\,(H\zeta-\nabla O)$ with $\zeta_0=0$ and $O=\sum_x\cos\theta_P(x)$, using B's \code{grad\_action!},
\code{hvp!} and \code{grad\_source!} (\code{src/est/LangevinTangent.jl}).
Neither the main chain nor the side walkers have an accept/reject step, so they sample an $\eps$-dependent distribution and
every quantity needs $\eps\to0$. A Metropolis step on the Langevin proposal would have accepted 98.1 to 99.9\,\% of the
steps (\code{results/G1/g1\_acceptance.md}).
\item \textbf{Segments.} Each replica is one long Langevin chain at one step size (the three step sizes are separate
runs with their own seeds). The chain is never restarted. It is cut into consecutive pieces of length $T_{\max}=2/\beta$,
the \emph{segments} (800, 400, 200 steps at the three step sizes). At the start of a segment, where the field is $Z_0$,
the tangent is set to zero and $N_w=4$ side walkers are copied from $Z_0$. The main chain then continues and carries the
tangent; the side walkers evolve with independent noise and no tangent. The eight horizons $\beta T=0.25,\dots,2$ are
checkpoints inside the same segment, at which all quantities are recorded. At the end of the segment the side walkers are
discarded, and the end point of the main chain is the $Z_0$ of the next segment. One segment gives one sample of each
estimator at each horizon; $N$ below counts segments ($8\times12\,500$ per step size).
\item \textbf{Estimators} of $\partial_\beta\langle g\rangle$ for $g=O/V$:
\begin{align*}
\text{standard:}&\quad \big(\langle O^2\rangle-\langle O\rangle^2\big)/V, &
\text{dropped:}&\quad \big\langle\nabla g(Z_T)\cdot\zeta_T\big\rangle,\\
\text{lagged product:}&\quad \text{dropped}+\mathrm{cov}\big(O(Z_0),\,g(Z_T)\big), &
\text{walker average:}&\quad \text{dropped}+\mathrm{cov}\big(g(Z_0),\,\textstyle\frac1{N_w}\sum_w O(Z'^{(w)}_T)\big).
\end{align*}
\item \textbf{Runs.} Three step sizes per point, $\eps\beta=0.0025,\,0.005,\,0.01$, each with 8 replicas of 12\,500 segments
and its own seeds. Errors come from the $\Gamma$-method (ADerrors), one ensemble ID per replica. The value at $\eps=0$ is a
weighted linear fit of the three step sizes; the parabola through the three points is a check.
The headline horizon $\beta T=1$ was fixed from pilot runs before production.
\end{itemize}

\section{Deterministic cross-checks}
\begin{itemize}
\item Explicit tangent against \code{Series\{Float64,2\}}, same seed and noise, 100 to 400 steps at each $(L,\beta)$:
largest relative deviation $1.8\times10^{-14}$ for $\zeta$ and $1.6\times10^{-15}$ for $\nabla O\cdot\zeta$.
\item The field with the tangent on equals the field with the tangent off bit for bit, so the plaquette below is that of
the tangent-off dynamics.
\item The explicit tangent equals the finite difference of two walkers at $\beta\pm10^{-5}$ with shared noise to $2\times10^{-8}$.
\item 170 of 170 checks pass (\code{src/est/g1\_checks.jl}). B's \code{u1\_checks.jl}: 1687 of 1687 pass.
The test in \code{src/mc/Lattice.jl/test/} fails with the error B already reported (\code{Phi4\_params} called with two arguments).
\end{itemize}

\section{Plaquette of the Langevin chain against the exact table and against B}
\begin{center}\small
\begin{tabular}{@{}cc lc l r l r l@{}}
\toprule
$L$ & $\beta$ & Langevin, $\eps\to0$ (linear) & $\chi^2$ (1 dof) & exact (torus) & pull & quadratic & pull & B (HMC, G0)\\
\midrule
""" + plaq + r"""
\bottomrule
\end{tabular}
\end{center}
{\small Pull $=$ (value $-$ exact)/error. The Langevin values carry a step-size error of 0.2 to 0.5\,\% at the smallest $\eps$,
removed by the fit.}

\section{$\dd\langle\text{plaquette}\rangle/\dd\beta$ at $\eps\to0$ against the exact torus value}
\begin{center}\small
\begin{tabular}{@{}cc l lr lr lr lr@{}}
\toprule
 & & & \multicolumn{2}{c}{standard} & \multicolumn{2}{c}{dropped} & \multicolumn{2}{c}{lagged product} & \multicolumn{2}{c}{walker average}\\
\cmidrule(lr){4-5}\cmidrule(lr){6-7}\cmidrule(lr){8-9}\cmidrule(l){10-11}
$L$ & $\beta$ & exact & value & pull & value & pull & value & pull & value & pull\\
\midrule
""" + headline + r"""
\bottomrule
\end{tabular}
\end{center}
{\small Values at $\eps\to0$ (linear fit); the three tangent treatments are at the headline horizon $\beta T=1$. The pull is
against the exact torus value for the same $L$; bold marks $|\text{pull}|>2$. Lagged product: $\chi^2=1.5$ for 4 points.
Walker average: $\chi^2=5.0$ for 4 points. ``Dropped'' is shown at the same horizon for comparison; its bias is expected.}

\begin{figure}[H]
\centering
\includegraphics[width=\linewidth]{g1_estimators.pdf}
\caption{Top: bias of the tangent term alone (blue) and the residual term measured directly (crosses); they agree, and both
shrink with the horizon. Points whose value is negative or below $2\times10^{-4}$ are not drawn. Bottom: deviation from exact
of the three treatments; the grey band is the standard estimator $\pm1\sigma$. ``Dropped'' lies below the plotted range at
short horizons.}
\end{figure}

Bias of the ``dropped'' treatment, (dropped $-$ exact)/exact in per cent, at $\eps\to0$:
\begin{center}\small
\begin{tabular}{@{}cc rrrrrr@{}}
\toprule
$L$ & $\beta$ & """ + bias_head + r"""\\
\midrule
""" + bias + r"""
\bottomrule
\end{tabular}
\end{center}
{\small At $\beta=2$ the residual has a slow component, so the bias is still 2 to 6\,\% at $\beta T=2$.}

\section{Error scaling, cost, and the tail of the tangent}
\begin{itemize}
\item \textbf{Error scaling.} Errors from the first $N/64$, $N/16$, $N/4$ and $N$ segments give a slope of $\log(\text{error})$
against $\log N$ of $-0.495\pm0.019$ over all 48 combinations of point, step size and estimator (range $-0.536$ to $-0.461$).
The $\Gamma$-method errors match the scatter of the 8 replica means: the mean squared ratio over all horizons and step sizes is
1.06 (lagged), 1.04 (walker), 1.14 (dropped). $\tau_{\rm int}$ is 0.5 segments.
\item \textbf{Cost ratio}, measured: one tangent walker costs $c=2.86(3)$, $2.81(4)$ at $L=4$ and $2.74(1)$, $2.70(3)$ at
$L=8$ ($\beta=1,2$) standard walkers in wall-clock time. Using $\nabla O=-\nabla S/\beta$, valid for the $\beta$-source only,
$c=1.98$ to $2.01$. The walker average costs $c+N_w$.
\item \textbf{Equal cost.} In these runs the tangent estimators are less efficient than the standard one for this global
observable: $\mathrm{Var}_{\rm std}/(c\,\mathrm{Var})$ is 0.06 to 0.14 for the lagged product and 0.04 to 0.16 for the walker
average. The setup was not optimised for this (one tangent sample per segment of length $2/\beta$).
\item \textbf{Not in these numbers: the step-size extrapolation.} $c$ and the ratio above are per Langevin step at one step
size (the smallest), with both estimators on the same Langevin chain. In these runs the extrapolation costs both sides the
same factor of about 2.8 against a single run at the smallest $\eps$: 1.84 in time for the two coarser step sizes, and 1.5 in
the variance of the value at $\eps=0$. Against a standard estimator on exact HMC, which needs no extrapolation, that factor
counts against the tangent. This comparison was not made.
\end{itemize}

\begin{figure}[H]
\centering
\includegraphics[width=\linewidth]{g1_diagnostics.pdf}
\caption{(a) Step-size extrapolation at $\beta T=1$; open symbols are the values at $\eps=0$. (b) Error against the number of
segments. (c) Variance of one segment against the horizon: the tangent term grows by a factor of about 120 between
$\beta T=0.25$ and $2$. (d) Fraction of segments with $|\nabla g\cdot\zeta_T|$ above $x$: the tail gets heavier with the horizon.}
\end{figure}

\section{Findings and open points}
\begin{itemize}
\item \textbf{Growth of the tangent (for G2).} $\langle|\zeta_T|^2\rangle$ doubles every $\Delta T\approx0.25/\beta$, a rate
of about $2.7\,\beta$ per unit time at both volumes, while its median grows roughly linearly: rare paths dominate.
The kurtosis of the tangent term rises from 3--7 at $\beta T\le0.75$ to 46--300 at $\beta T=2$. So ``dropped'' cannot be made
accurate by a long horizon here: at $\beta=2$ it is still 9 to 11\,\% low at $\beta T=1$.
\item \textbf{Unsure 1: lagged product away from the headline horizon.} Over all 32 horizon values, 4 lagged pulls exceed
$2\sigma$ ($\chi^2=57$ for 32 correlated values), against 1 of 32 for the walker average ($\chi^2=31$). Two of the four are at
$L=8$, $\beta=2$, $\beta T\le0.5$ ($+2.5\sigma$, $+2.7\sigma$), where the standard estimator on the same chains is also high
($+1.9\sigma$) and the walker average is not. I read this as one fluctuation of those main chains, but have not proved it.
\item \textbf{Unsure 2: step-size ansatz.} Three step sizes give one degree of freedom. The linear fits are acceptable
(mean $\chi^2$ 0.93 and 0.76), and at the headline horizon the parabola agrees with exact within $2\sigma$ of its three times
larger errors, except lagged at $L=4$, $\beta=2$ (fit $\chi^2=6.6$, parabola $+2.3\sigma$).
\item \textbf{Unsure 3: slow component at $\beta=2$.} The residual decays more slowly at $\beta=2$ than at $\beta=1$.
I suspect topological sectors but did not measure the charge.
\item \textbf{Not done:} HMC and friction-HMC tangents, other observables, $\beta=4$ and $8$ (G2).
\end{itemize}

\section{Reproduce}
{\small\raggedright
\code{julia -{}-project=. src/est/g1\_checks.jl}\\
\code{sh results/G1/run\_g1.sh 4} \quad (29 min on 4 cores, seeds in the script)\\
\code{julia -{}-project=. src/est/g1\_analysis.jl results/G1/data results/G1}\\
\code{julia -{}-project=. src/est/g1\_cost.jl results/G1/g1\_cost.md}\\
\code{python3 src/est/g1\_plot.py results/G1}\\[2pt]
Full tables: \code{results/G1/g1\_table.md}; one line per result: \code{ledger/C.md}.}

\end{document}
"""
open(out, "w").write(tex)
print("wrote", out)
