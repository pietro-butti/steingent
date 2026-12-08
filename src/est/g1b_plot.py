# G1b production plots from the csv files written by g1b_analysis.jl.
#
# Run from the repository root:
#     python3 src/est/g1b_plot.py results/G1b prod [pdf]
#
# Writes g1b_<prefix>_headline.png: one column per (L, beta);
#   row 1: deviation from exact, (value - exact)/exact in per cent, of the values at eps → 0 at the headline horizon, per variant;
#   row 2: step-size dependence of the walker average at the headline horizon, with the fits;
#   row 3: variance ratio of the walker average (eps → 0) against the horizon.
# Colour = walker (HMC-like, SMD); filled marker = leapfrog, open marker = OMF2; OMF4 in grey.

import csv
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

out = sys.argv[1] if len(sys.argv) > 1 else "results/G1b"
prefix = sys.argv[2] if len(sys.argv) > 2 else "prod"
ext_ = sys.argv[3] if len(sys.argv) > 3 else "png"
HEAD = 2.0
SURF, INK, INK2, MUTED, GRID, AXIS = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
WCOL = {"hmc": "#2a78d6", "smd": "#eb6834"}
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.5, "axes.titlesize": 9, "axes.labelsize": 8.5,
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "axes.edgecolor": AXIS, "axes.linewidth": 0.8, "axes.labelcolor": INK2, "text.color": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelcolor": INK2, "ytick.labelcolor": INK2,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "grid.linestyle": "-",
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "legend.fontsize": 8,
    "lines.linewidth": 1.4, "errorbar.capsize": 0,
})
TXT = ("walker", "integrator", "est", "form")


def read(name):
    with open(f"{out}/g1b_{prefix}_{name}.csv") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        for k, v in r.items():
            if k not in TXT:
                r[k] = float(v)
    return rows


pts, ext = read("points"), read("extrap")
points = sorted({(int(r["L"]), r["beta"]) for r in ext})
variants = [v for v in (("hmc", "leapfrog"), ("hmc", "omf2"), ("smd", "leapfrog"), ("smd", "omf2"), ("hmc", "omf4"))
            if any(r["walker"] == v[0] and r["integrator"] == v[1] for r in ext)]
VN = {("hmc", "leapfrog"): "HMC-like\nleapfrog", ("hmc", "omf2"): "HMC-like\nOMF2", ("smd", "leapfrog"): "SMD\nleapfrog",
      ("smd", "omf2"): "SMD\nOMF2", ("hmc", "omf4"): "HMC-like\nOMF4"}


def style(w, i):
    col = MUTED if i == "omf4" else WCOL[w]
    return dict(color=col, marker="o" if i == "leapfrog" else ("s" if i == "omf2" else "^"),
                mfc=col if i == "leapfrog" else SURF, mec=col if i != "leapfrog" else SURF, mew=1.0 if i != "leapfrog" else 0.7, ms=5.5)


fig, axs = plt.subplots(3, len(points), figsize=(2.2 * len(points), 6.6), squeeze=False)
for c, (L, b) in enumerate(points):
    E = [r for r in ext if int(r["L"]) == L and r["beta"] == b]
    P = [r for r in pts if int(r["L"]) == L and r["beta"] == b]
    exact = E[0]["exact"] if E[0]["est"] not in ("reslag", "reswalk", "plaqT") else [r for r in E if r["est"] == "lagged"][0]["exact"]
    std = [r for r in P if r["est"] == "standard"][0]

    # row 1: eps → 0 at the headline horizon, per variant
    ax = axs[0, c]
    ax.axhspan(100 * (std["val"] - std["err"] - exact) / exact, 100 * (std["val"] + std["err"] - exact) / exact, color=MUTED, alpha=0.22, lw=0)
    ax.axhline(0, color=INK, lw=0.8)
    vs = [v for v in variants if any(r["walker"] == v[0] and r["integrator"] == v[1] for r in E)]
    for k, (w, i) in enumerate(vs):
        for est, dx, col, mk in (("lagged", -0.14, "#eb6834", "s"), ("walker", 0.14, "#1baf7a", "D")):
            r = [r for r in E if r["walker"] == w and r["integrator"] == i and r["est"] == est and abs(r["Tsb"] - HEAD) < 1e-9][0]
            ax.errorbar([k + dx], [100 * (r["val"] - exact) / exact], yerr=[100 * r["err"] / exact], color=col, marker=mk, mec=SURF, mew=0.7, ms=6, elinewidth=1.2)
    ax.set_xticks(range(len(vs)))
    ax.set_xticklabels([VN[v] for v in vs], fontsize=6.5)
    ax.set_xlim(-0.5, len(vs) - 0.5)
    ax.set_title(f"L = {L}, β = {b:g}" + ("  (*)" if (L, b) == (8, 2.0) else ""), color=INK)
    ax.grid(axis="x", visible=False)
    if c == 0:
        ax.set_ylabel("eps → 0: deviation [%]")

    # row 2: step-size dependence of the walker average
    ax = axs[1, c]
    ax.axhline(0, color=INK, lw=0.8)
    for (w, i) in vs:
        st = style(w, i)
        s = sorted([r for r in P if r["walker"] == w and r["integrator"] == i and r["est"] == "walker" and abs(r["Tsb"] - HEAD) < 1e-9], key=lambda r: r["eps"])
        e = [r for r in E if r["walker"] == w and r["integrator"] == i and r["est"] == "walker" and abs(r["Tsb"] - HEAD) < 1e-9][0]
        x = np.array([r["x"] for r in s]); y = 100 * (np.array([r["val"] for r in s]) - exact) / exact
        ax.errorbar(x, y, yerr=100 * np.array([r["err"] for r in s]) / exact, ls="none", elinewidth=1.0, **st)
        xx = np.linspace(0, x[-1] * 1.03, 40)
        epsx = s[-1]["eps"] / s[-1]["x"]                      # eps = x * eps_max
        if e["form"] == "eps4":
            yy = e["val"] + e["slope4"] * (xx * epsx) ** 4
        else:
            yy = e["val"] + e["slope2"] * (xx * epsx) ** 2
        ax.plot(xx, 100 * (yy - exact) / exact, color=st["color"], lw=0.9)
    ax.set_xlabel("eps / eps_max")
    ax.set_xlim(left=0)
    if c == 0:
        ax.set_ylabel("walker average: deviation [%]")

    # row 3: variance ratio against the horizon, eps → 0
    ax = axs[2, c]
    for (w, i) in vs:
        if i == "omf4":
            continue
        st = style(w, i)
        s = sorted([r for r in E if r["walker"] == w and r["integrator"] == i and r["est"] == "walker"], key=lambda r: r["Tsb"])
        ax.plot([r["Tsb"] for r in s], [r["var_ratio"] for r in s], **st)
    ax.axvline(HEAD, color=AXIS, lw=0.8, zorder=0)
    ax.axhline(1.0, color=INK, lw=0.8)
    ax.set_ylim(bottom=0)
    ax.set_xlabel("horizon T √β")
    if c == 0:
        ax.set_ylabel("variance ratio, eps → 0")
h1 = [Line2D([], [], color="#eb6834", marker="s", mec=SURF, ms=6, ls="none"), Line2D([], [], color="#1baf7a", marker="D", mec=SURF, ms=6, ls="none"),
      Line2D([], [], color=MUTED, lw=6, alpha=0.3)]
fig.legend(h1, ["top row:  lagged product", "walker average", "standard estimator ± 1σ"], loc="upper left", bbox_to_anchor=(0.01, 0.962), ncol=3, handlelength=1.2, columnspacing=1.4)
h2 = [Line2D([], [], **style("hmc", "leapfrog")), Line2D([], [], **style("hmc", "omf2")), Line2D([], [], **style("smd", "leapfrog")), Line2D([], [], **style("smd", "omf2"))]
l2 = ["rows 2, 3:  HMC-like leapfrog", "HMC-like OMF2", "SMD leapfrog", "SMD OMF2"]
if ("hmc", "omf4") in variants:
    h2.append(Line2D([], [], **style("hmc", "omf4"))); l2.append("HMC-like OMF4")
fig.legend(h2, l2, loc="upper left", bbox_to_anchor=(0.01, 0.932), ncol=5, handlelength=1.6, columnspacing=1.2)
fig.suptitle("G1b: tangent estimators with molecular-dynamics walkers, headline horizon T√β = 2", fontsize=10, x=0.01, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.905))
fig.savefig(f"{out}/g1b_{prefix}_headline.{ext_}", **({"dpi": 200} if ext_ == "png" else {}))
print("wrote", f"{out}/g1b_{prefix}_headline.{ext_}")
