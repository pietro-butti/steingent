# Builds the report on G1 rerun on HMC ensembles from the csv files of results/G1/hmc (tables generated, not typed).
# Usage: python3 -I make_g1h_report_tex.py <repo>/results/G1/hmc G1_hmc_report.tex prose.json ; tectonic G1_hmc_report.tex
import csv, json, math, sys

res, out, prose_path = sys.argv[1], sys.argv[2], sys.argv[3]
P = json.load(open(prose_path))


def read(name, text=("est", "steps")):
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


def num(s):
    return s.replace("-", "$-$") if s.startswith("-") else s


def pull(p, mark=True):
    s = f"${p:+.2f}$"
    return f"\\textbf{{{s}}}" if mark and abs(p) > 2 else s


ext = read("g1h_extrap.csv")
pts = read("g1h_points.csv")
merit = read("g1h_merit.csv")
cost = read("g1h_cost.csv")
points = sorted({(int(r["L"]), r["beta"]) for r in ext})
JH = {(L, b): [r["j"] for r in ext if int(r["L"]) == L and r["beta"] == b and abs(r["betaT"] - 1.0) < 1e-9][0] for (L, b) in points}


def ex_row(L, b, est, bT=1.0):
    return [r for r in ext if int(r["L"]) == L and r["beta"] == b and r["est"] == est and abs(r["betaT"] - bT) < 1e-9][0]


def std_row(L, b):
    return [r for r in pts if int(r["L"]) == L and r["beta"] == b and r["est"] == "standard"][0]


# --- headline table
rows = []
for (L, b) in points:
    exact = ex_row(L, b, "lagged")["exact"]
    s = std_row(L, b)
    cells = [f"{L}", f"{b:g}", f"{exact:.6f}", fmt(s["val"], s["err"]), pull((s["val"] - exact) / s["err"])]
    for est in ("dropped", "lagged", "walker"):
        r = ex_row(L, b, est)
        cells += [fmt(r["val"], r["err"]), pull(r["pull"])]
    rows.append(" & ".join(cells) + " \\\\")
headline = "\n".join(rows)

# --- step-size dependence at the headline horizon: pulls at the three single step sizes
rows = []
for (L, b) in points:
    exact = ex_row(L, b, "lagged")["exact"]
    cells = [f"{L}", f"{b:g}"]
    for est in ("lagged", "walker"):
        p = sorted([r for r in pts if int(r["L"]) == L and r["beta"] == b and r["est"] == est and r["j"] == JH[(L, b)]], key=lambda r: r["eps"])
        cells += [fmt(r["val"], r["err"]) + " [" + pull((r["val"] - exact) / r["err"], mark=False) + "]" for r in p]
    rows.append(" & ".join(cells) + " \\\\")
steps_tab = "\n".join(rows)

# --- bias of dropped
hs = [0.25, 0.5, 0.75, 1.0, 1.5, 2.0]
rows = []
for (L, b) in points:
    cells = [f"{L}", f"{b:g}"]
    for h in hs:
        r = ex_row(L, b, "dropped", h)
        v = 100 * (r["val"] - r["exact"]) / r["exact"]
        cells.append(("$+$" if v > 0 else "") + num(fmt(v, 100 * r["err"] / r["exact"])))
    rows.append(" & ".join(cells) + " \\\\")
bias = "\n".join(rows)
bias_head = " & ".join(f"$\\beta T={h:g}$" for h in hs)

# --- cost and merit at the headline horizon
rows = []
for (L, b) in points:
    c = sorted([x for x in cost if int(x["L"]) == L and x["beta"] == b], key=lambda x: x["eps"])
    for est, name in (("lagged", "lagged product"), ("walker", "walker average")):
        m = [r for r in merit if int(r["L"]) == L and r["beta"] == b and r["est"] == est]
        full = [r for r in m if r["eps"] == 0][0]
        coarse = max((r for r in m if r["eps"] > 0), key=lambda r: r["eps"])
        rows.append(" & ".join([f"{L}", f"{b:g}", name, f"{c[0]['gen_ms']:.3f}",
                                f"{full['var_ratio']:.2f}", f"{full['side_over_gen']:.0f}", f"{full['merit']:.3f}",
                                f"{coarse['var_ratio']:.2f}", f"{coarse['side_over_gen']:.1f}", f"{coarse['merit']:.3f}",
                                pull(coarse["pull"], mark=False)]) + " \\\\")
merit_tab = "\n".join(rows)

# --- diagnostic at L = 4, beta = 1, headline horizon: independent sets per step size
EXACT41 = 0.354390521
dvals = {}
for name, sub in (("production", ""), ("repeat", "repeat/"), ("small step", "small_eps/")):
    for r in read(sub + "g1h_points.csv"):
        if int(r["L"]) == 4 and r["beta"] == 1.0 and abs(r["T"] - 1.0) < 1e-9 and r["est"] in ("lagged", "walker"):
            dvals.setdefault((r["est"], r["eps"]), []).append((r["val"], r["err"]))
rows = []
for eps in sorted({e for (_, e) in dvals}):
    cells = [f"{eps:g}", f"{len(dvals[('lagged', eps)])}"]
    for est in ("lagged", "walker"):
        v = dvals[(est, eps)]
        w = [1 / e ** 2 for _, e in v]
        m = sum(wi * x for wi, (x, _) in zip(w, v)) / sum(w)
        e = 1 / math.sqrt(sum(w))
        cells += [fmt(m, e), f"${m - EXACT41:+.4f}$", f"${(m - EXACT41) / e:+.1f}$"]
    rows.append(" & ".join(cells) + " \\\\")
diag_tab = "\n".join(rows)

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

{\LARGE\bfseries G1 on HMC ensembles: tangent estimator of $\dd\langle P\rangle/\dd\beta$}\\[3pt]
{\small """ + P["meta"] + r"""}

\medskip
\fbox{\parbox{\dimexpr\linewidth-2\fboxsep-2\fboxrule}{\textbf{Result.} """ + P["verdict"] + r"""}}

\section{What was done}
""" + P["method"] + r"""

\section{$\dd\langle\text{plaquette}\rangle/\dd\beta$ at $\eps\to0$, headline horizon $\beta T=1$}
\begin{center}\small
\begin{tabular}{@{}cc l lr lr lr lr@{}}
\toprule
 & & & \multicolumn{2}{c}{standard (ensemble)} & \multicolumn{2}{c}{dropped} & \multicolumn{2}{c}{lagged product} & \multicolumn{2}{c}{walker average}\\
\cmidrule(lr){4-5}\cmidrule(lr){6-7}\cmidrule(lr){8-9}\cmidrule(l){10-11}
$L$ & $\beta$ & exact & value & pull & value & pull & value & pull & value & pull\\
\midrule
""" + headline + r"""
\bottomrule
\end{tabular}
\end{center}
{\small """ + P["headline_caption"] + r"""}

\begin{center}\footnotesize\setlength{\tabcolsep}{3pt}
\begin{tabular}{@{}cc lll lll@{}}
\toprule
 & & \multicolumn{3}{c}{lagged product at one step size (smallest first)} & \multicolumn{3}{c}{walker average at one step size (smallest first)}\\
\cmidrule(lr){3-5}\cmidrule(l){6-8}
$L$ & $\beta$ & $\eps\beta=0.0025$ & $0.005$ & $0.01$ & $\eps\beta=0.0025$ & $0.005$ & $0.01$\\
\midrule
""" + steps_tab + r"""
\bottomrule
\end{tabular}
\end{center}
{\small """ + P["steps_caption"] + r"""}

\begin{figure}[t!]
\centering
\includegraphics[width=\linewidth]{g1h_estimators.pdf}
\caption{""" + P["fig1_caption"] + r"""}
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

\section{Cost: generation against side runs}
""" + P["cost_text"] + r"""
\begin{center}\small\setlength{\tabcolsep}{4.5pt}
\begin{tabular}{@{}cc l c ccc cccc@{}}
\toprule
 & & & generation & \multicolumn{3}{c}{$\eps\to0$ (three step sizes)} & \multicolumn{4}{c}{largest step size only}\\
\cmidrule(lr){5-7}\cmidrule(l){8-11}
$L$ & $\beta$ & estimator & [ms/conf.] & var.\ ratio & side/gen. & merit & var.\ ratio & side/gen. & merit & pull\\
\midrule
""" + merit_tab + r"""
\bottomrule
\end{tabular}
\end{center}
{\small """ + P["merit_caption"] + r"""}

\section{Diagnostic at $L=4$, $\beta=1$, $\beta T=1$}
""" + P["diag_text"] + r"""
\begin{center}\small
\begin{tabular}{@{}cc lrr lrr@{}}
\toprule
 & & \multicolumn{3}{c}{lagged product} & \multicolumn{3}{c}{walker average}\\
\cmidrule(lr){3-5}\cmidrule(l){6-8}
$\eps$ & sets & mean & mean $-$ exact & in $\sigma$ & mean & mean $-$ exact & in $\sigma$\\
\midrule
""" + diag_tab + r"""
\bottomrule
\end{tabular}
\end{center}
{\small """ + P["diag_caption"] + r"""}

\section{Error scaling and the tail of the tangent}
""" + P["scaling"] + r"""

\begin{figure}[H]
\centering
\includegraphics[width=\linewidth]{g1h_diagnostics.pdf}
\caption{""" + P["fig2_caption"] + r"""}
\end{figure}

\section{Findings and open points}
""" + P["findings"] + r"""

\end{document}
"""
open(out, "w").write(tex)
print("wrote", out)
