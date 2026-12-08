# G1b pilot plot from g1b_pilot_points.csv (written by g1b_analysis.jl).
#
# Run from the repository root:
#     python3 src/est/g1b_pilot_plot.py results/G1b [pdf]
#
# One column per walker and integrator; colour = trajectory length (HMC-like) or friction (SMD);
# rows: bias of "dropped", variance ratio, merit, against the horizon. Filled diamonds: walker average;
# open squares: lagged product.

import csv
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.lines import Line2D

out = sys.argv[1] if len(sys.argv) > 1 else "results/G1b"
ext_ = sys.argv[2] if len(sys.argv) > 2 else "png"
SURF, INK, INK2, MUTED, GRID, AXIS = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
RAMP = ["#86b6ef", "#2a78d6", "#104281"]          # one hue, light to dark: parameter 0.5, 1, 2
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.5, "axes.titlesize": 9, "axes.labelsize": 8.5,
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "axes.edgecolor": AXIS, "axes.linewidth": 0.8, "axes.labelcolor": INK2, "text.color": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelcolor": INK2, "ytick.labelcolor": INK2,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "grid.linestyle": "-",
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "legend.fontsize": 8,
    "lines.linewidth": 1.5,
})
with open(f"{out}/g1b_pilot_points.csv") as f:
    rows = list(csv.DictReader(f))
for r in rows:
    for k, v in r.items():
        if k not in ("walker", "integrator", "est"):
            r[k] = float(v)
variants = [("hmc", "leapfrog"), ("hmc", "omf2"), ("smd", "leapfrog"), ("smd", "omf2")]
variants = [v for v in variants if any(r["walker"] == v[0] and r["integrator"] == v[1] for r in rows)]
WN = {"hmc": "HMC-like", "smd": "SMD"}
IN = {"leapfrog": "leapfrog", "omf2": "OMF2", "omf4": "OMF4"}


def curve(w, i, est, p):
    s = sorted([r for r in rows if r["walker"] == w and r["integrator"] == i and r["est"] == est and abs(r["p"] - p) < 1e-9], key=lambda r: r["Tsb"])
    return s


fig, axs = plt.subplots(3, len(variants), figsize=(2.2 * len(variants), 6.3), sharex=True, sharey="row", squeeze=False)
for c, (w, i) in enumerate(variants):
    ps = sorted({r["p"] for r in rows if r["walker"] == w and r["integrator"] == i and r["p"] > 0})
    x0 = [r for r in rows if r["walker"] == w and r["integrator"] == i and r["p"] > 0][0]["x"]
    for k, p in enumerate(ps):
        col = RAMP[k]
        d = curve(w, i, "dropped", p)
        t = [r["Tsb"] for r in d]
        bias = [abs(r["val"] / r["exact"] - 1) for r in d]
        axs[0, c].plot(t, bias, color=col, marker="o", ms=4, mec=SURF, mew=0.6)
        for est, mk, kw in (("walker", "D", dict(mfc=col, mec=SURF, mew=0.6, ms=5)), ("lagged", "s", dict(mfc=SURF, mec=col, mew=1.0, ms=4, lw=0.9))):
            s = curve(w, i, est, p)
            axs[1, c].plot(t, [r["var_ratio"] for r in s], color=col, marker=mk, **kw)
            axs[2, c].plot(t, [r["merit"] for r in s], color=col, marker=mk, **kw)
    axs[0, c].set_yscale("log")
    axs[0, c].set_title(f"{WN[w]}, {IN[i]}\n(eps/eps_max = {x0:.2f})", color=INK)
    axs[2, c].axhline(1.0, color=INK, lw=0.8)
    axs[2, c].set_xlabel("horizon T √β")
    axs[2, c].set_xticks([0, 2, 4, 6, 8])
axs[0, 0].set_ylabel("|dropped − exact| / exact")
axs[1, 0].set_ylabel("variance ratio")
axs[2, 0].set_ylabel("merit")
for a in axs[1:, :].ravel():
    a.set_ylim(bottom=0)
h = [Line2D([], [], color=RAMP[k], lw=2.5) for k in range(3)] + \
    [Line2D([], [], color=INK2, marker="D", mfc=INK2, mec=SURF, ms=5, lw=1.5), Line2D([], [], color=INK2, marker="s", mfc=SURF, mec=INK2, ms=4, lw=0.9)]
fig.legend(h, ["τ√β (HMC-like) or γ/√β (SMD) = 0.5", "1", "2", "walker average (N$_w$ = 4)", "lagged product"], loc="upper left",
           bbox_to_anchor=(0.01, 0.955), ncol=5, handlelength=1.6, columnspacing=1.2)
fig.suptitle("G1b pilot, L = 8, β = 2: bias of “dropped”, variance ratio and merit against the horizon", fontsize=10, x=0.01, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.92))
fig.savefig(f"{out}/g1b_pilot.{ext_}", **({"dpi": 200} if ext_ == "png" else {}))
print("wrote", f"{out}/g1b_pilot.{ext_}")
