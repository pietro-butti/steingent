# Builds the one-page report on the HMC production ensembles from the csv files of results/G1/hmc.
# Usage: python3 -I make_ens_report_tex.py <repo>/results/G1/hmc ens_report.tex <commit> ; tectonic ens_report.tex
import csv, math, sys

res, out, commit = sys.argv[1], sys.argv[2], sys.argv[3]


def read(name, text=()):
    with open(f"{res}/{name}") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        for k, v in r.items():
            if k not in text:
                r[k] = float(v)
    return rows


def fmt(v, e):
    if not (e > 0) or not math.isfinite(e):
        return f"{v:.6g}"
    d = max(0, 1 - math.floor(math.log10(e)))
    return f"{v:.{d}f}({round(e * 10 ** d)})"


def pull(p):
    s = f"${p:+.2f}$"
    return f"\\textbf{{{s}}}" if abs(p) > 2 else s


obs = read("ens_obs.csv", text=("name", "unit"))
runs = read("ens_runs.csv")
cost = read("g1h_cost.csv")
points = [(int(r["L"]), r["beta"]) for r in runs]


def ob(L, b, name):
    return [r for r in obs if int(r["L"]) == L and r["beta"] == b and r["name"] == name][0]


QN = [("plaquette", r"$\langle P\rangle$"), ("du/dbeta", r"$\partial_\beta\langle P\rangle$"), ("W(A=2)", r"$W(A{=}2)$"),
      ("W(A=4)", r"$W(A{=}4)$"), ("chi_t", r"$\chi_t$")]

# observables: three lines per ensemble
lines = []
for (L, b) in points:
    v = " & ".join(fmt(ob(L, b, q)["val"], ob(L, b, q)["err"]) for q, _ in QN)
    e = " & ".join(f"{ob(L, b, q)['exact']:.6f}" for q, _ in QN)
    p = " & ".join(pull(ob(L, b, q)["pull"]) for q, _ in QN)
    lines.append(f"{L} & {b:g} & HMC & {v} \\\\\n & & exact & {e} \\\\\n & & pull & {p} \\\\")
obs_tab = "\n\\addlinespace[2pt]\n".join(lines)
phys = [ob(L, b, q) for (L, b) in points for q, _ in QN]
chi2 = sum(r["pull"] ** 2 for r in phys)
maxpull = max(abs(r["pull"]) for r in phys)
ratio2 = sum((r["err_scatter"] / r["err"]) ** 2 for r in phys) / len(phys)

# runs, cost and error analysis: one line per ensemble
lines = []
for r in runs:
    L, b = int(r["L"]), r["beta"]
    c = [x for x in cost if int(x["L"]) == L and x["beta"] == b][0]
    edh = ob(L, b, "<exp(-dH)>")
    lines.append(" & ".join([
        f"{L}", f"{b:g}", f"{int(r['nrep'])}$\\times${int(r['n_conf'])}", f"{r['acceptance']:.4f}", fmt(edh["val"], edh["err"]),
        f"{r['grad_per_update'] * r['n_skip']:.0f}", f"{c['gen_ms']:.3f}", f"{r['seconds']:.0f}", f"{r['bytes'] / 1e9:.2f}",
        fmt(ob(L, b, "plaquette")["tau"], ob(L, b, "plaquette")["dtau"]), fmt(ob(L, b, "du/dbeta")["tau"], ob(L, b, "du/dbeta")["dtau"]),
        fmt(ob(L, b, "chi_t")["tau"], ob(L, b, "chi_t")["dtau"]), f"{r['q_changes']:.2f}"]) + " \\\\")
run_tab = "\n".join(lines)
r0 = runs[0]
nconf_tot = sum(int(r["nrep"] * r["n_conf"]) for r in runs)
core_s = sum(r["seconds"] for r in runs)
upd_s = sum(r["nrep"] * r["n_conf"] * [x for x in cost if int(x["L"]) == int(r["L"]) and x["beta"] == r["beta"]][0]["gen_ms"] for r in runs) / 1e3

tex = r"""\documentclass[9pt,a4paper]{extarticle}
\usepackage[a4paper,margin=15mm,top=13mm,bottom=13mm]{geometry}
\usepackage[T1]{fontenc}
\usepackage{lmodern,microtype}
\usepackage{amsmath,amssymb}
\usepackage{booktabs,graphicx,caption,float}
\usepackage[hidelinks]{hyperref}
\captionsetup{font=small,labelfont=bf,skip=3pt}
\setlength{\parindent}{0pt}\setlength{\parskip}{3.5pt}
\emergencystretch=3em
\pagestyle{empty}
\newcommand{\code}[1]{\texttt{\small #1}}
\newcommand{\head}[1]{\par\smallskip{\normalsize\bfseries #1}\par}
\begin{document}

{\Large\bfseries Production ensembles for G1: HMC generation of 2D U(1) configurations}\\[2pt]
{\small steingent, Agent C \;$\cdot$\; 8 December 2026 \;$\cdot$\; generator: B's \code{src/mc/u1\_main.jl} at code \code{""" + commit + r"""}
\;$\cdot$\; Julia 1.11.9, 4 cores}

\head{Set-up}
B's G0 production set-up, unchanged: HMC with accept/reject, OMF2 integrator, trajectory length 1 ($n_{\rm md}=6$, step $1/6$),
one global instanton update after every trajectory, cold start, """ + f"{int(r0['n_therm'])}" + r""" thermalisation trajectories.
One configuration is stored every """ + f"{int(r0['n_skip'])}" + r""" trajectories, one file per configuration.
Per $(L,\beta)$: """ + f"{int(r0['nrep'])}" + r""" independent seeds $\times$ """ + f"{int(r0['n_conf'])}" + r""" configurations;
""" + f"{nconf_tot:,}".replace(",", r"\,") + r""" configurations in total.
The tangent side runs of G1 start from these files; nothing in the generation depends on them.

\head{Cost, acceptance and autocorrelation}
\begin{center}\small\setlength{\tabcolsep}{4.2pt}
\begin{tabular}{@{}cc c cc ccc c ccc c@{}}
\toprule
 & & & & & \multicolumn{4}{c}{cost} & \multicolumn{3}{c}{$\tau_{\rm int}$ [stored configurations]} & \\
\cmidrule(lr){6-9}\cmidrule(lr){10-12}
$L$ & $\beta$ & seeds$\times$conf. & acceptance & $\langle e^{-\Delta H}\rangle$ & $\nabla S$/conf. & ms/conf. & core s & GB &
$\langle P\rangle$ & $\partial_\beta\langle P\rangle$ & $\chi_t$ & $Q$ changes \\
\midrule
""" + run_tab + r"""
\bottomrule
\end{tabular}
\end{center}
{\small \emph{Cost.} ``$\nabla S$/conf.''\ is the number of gradient evaluations per stored configuration (13 per trajectory, counted by B's code).
``ms/conf.''\ is the time of the ten updates alone on one core, measured separately without file output
(\code{src/est/g1h\_cost.jl}); it adds up to """ + f"{upd_s:.0f}" + r"""\,s for all ensembles.
``core s'' is the time B's program reported, """ + f"{core_s:.0f}" + r"""\,s in total: it is dominated by writing one file per configuration.
\emph{Checks.} $\langle e^{-\Delta H}\rangle$ must be 1 for an exact algorithm. ``$Q$ changes'' is the fraction of consecutive stored
configurations with a different topological charge. $\tau_{\rm int}=0.5$ means no autocorrelation between stored configurations.}

\begin{figure}[H]
\centering
\includegraphics[width=0.97\linewidth]{ens_history.pdf}
\caption{Monte Carlo history: plaquette and topological charge of the first 400 stored configurations (4000 trajectories after
thermalisation) of the first seed of each ensemble. The line is the exact torus plaquette.}
\end{figure}

\head{Observables against the exact torus values}
\begin{center}\small
\begin{tabular}{@{}cc l lllll@{}}
\toprule
$L$ & $\beta$ & & """ + " & ".join(n for _, n in QN) + r""" \\
\midrule
""" + obs_tab + r"""
\bottomrule
\end{tabular}
\end{center}
{\small $\langle P\rangle$: mean plaquette. $\partial_\beta\langle P\rangle=V(\langle P^2\rangle-\langle P\rangle^2)$: the standard
(covariance) estimator of the G1 quantity. $W(A)$: Wilson loops of area 2 and 4, measured on the stored files.
$\chi_t=\langle Q^2\rangle/V$. Exact values from \code{reference/u1\_exact.md} (same $L$). Pull $=$ (value $-$ exact)/error; bold marks $|\text{pull}|>2$.
All """ + f"{len(phys)}" + r""" values: $\chi^2=""" + f"{chi2:.1f}" + r"""$, largest $|\text{pull}|=""" + f"{maxpull:.2f}" + r"""$ (the values of one ensemble are correlated).}

\head{Error analysis}
{\small Errors are from the $\Gamma$-method (ADerrors) on the per-configuration series, with every seed a separate ensemble ID and the
automatic window. As an independent check, the error from the scatter of the 8 seed means, divided by the $\Gamma$-method error, has a
mean square of """ + f"{ratio2:.2f}" + r""" over the """ + f"{len(phys)}" + r""" values above (expected 1).
Plaquette and charge recomputed from every stored file agree with the values the generator recorded.
Full tables and commands: \code{results/G1/hmc/ens\_table.md}, \code{results/G1/hmc/run\_ensembles.sh}, \code{results/G1/hmc/g1h\_cost.md}.}

\end{document}
"""
open(out, "w").write(tex)
print("wrote", out)
