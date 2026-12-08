# G1 on HMC ensembles: plots from the csv files written by g1h_analysis.jl.
#
# Run from the repository root:
#     python3 src/est/g1h_plot.py results/G1/hmc [pdf]
#
# Writes g1h_estimators.png (bias of "dropped" and deviation of the unbiased treatments against the horizon,
# eps → 0, one column per (L, beta)) and g1h_diagnostics.png (step-size dependence, error against N,
# variance against the horizon, tail of the tangent term). With the second argument `pdf`, vector files.

import csv
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

out = sys.argv[1] if len(sys.argv) > 1 else "results/G1/hmc"
ext_ = sys.argv[2] if len(sys.argv) > 2 else "png"
save_kw = {"dpi": 200} if ext_ == "png" else {}

SURF, INK, INK2, MUTED, GRID, AXIS = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
COL = {"dropped": "#2a78d6", "lagged": "#eb6834", "walker": "#1baf7a", "standard": INK2}
MRK = {"dropped": "o", "lagged": "s", "walker": "D", "standard": "^"}
NAME = {"dropped": "dropped", "lagged": "lagged product", "walker": "walker average", "standard": "standard (covariance)"}
RAMP = ["#86b6ef", "#3987e5", "#1c5cab", "#0d366b"]

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.5, "axes.titlesize": 9, "axes.labelsize": 8.5,
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "axes.edgecolor": AXIS, "axes.linewidth": 0.8, "axes.labelcolor": INK2, "text.color": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelcolor": INK2, "ytick.labelcolor": INK2,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "grid.linestyle": "-",
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "legend.fontsize": 8,
    "lines.linewidth": 1.6, "lines.markersize": 5, "errorbar.capsize": 0,
})


def read(name):
    with open(f"{out}/{name}") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        for k, v in r.items():
            if k != "est":
                r[k] = float(v)
    return rows


ext, pts, scal, diag, tails = (read(n) for n in ("g1h_extrap.csv", "g1h_points.csv", "g1h_scaling.csv", "g1h_diag.csv", "g1h_tails.csv"))
points = sorted({(int(r["L"]), r["beta"]) for r in ext})
HEAD = 1.0   # headline horizon beta*T
YMAX = 5.0   # range of the deviation panels in per cent (points outside are clipped)


def sel(rows, **kw):
    return [r for r in rows if all(abs(r[k] - v) < 1e-9 if isinstance(v, float) else r[k] == v for k, v in kw.items())]


def eb(ax, x, y, e, est, label=None, dx=0.0, **kw):
    ax.errorbar(np.asarray(x) + dx, y, yerr=e, color=COL[est], marker=MRK[est], mec=SURF, mew=0.8, ms=6,
                elinewidth=1.1, label=label, **kw)


# ------------------------------------------------------------------ figure 1: estimators against the horizon
fig, axs = plt.subplots(2, len(points), figsize=(2.2 * len(points), 5.3), sharex=True, squeeze=False)
for c, (L, b) in enumerate(points):
    g = {e: sorted(sel(ext, L=float(L), beta=b, est=e), key=lambda r: r["betaT"]) for e in ("dropped", "lagged", "walker", "reslag")}
    ex = g["dropped"][0]["exact"]
    s = sel(pts, L=float(L), beta=b, est="standard")[0]
    bt = np.array([r["betaT"] for r in g["dropped"]])

    ax = axs[0, c]
    bias = np.array([ex - r["val"] for r in g["dropped"]]) / ex
    be = np.array([r["err"] for r in g["dropped"]]) / ex
    res = np.array([r["val"] for r in g["reslag"]]) / ex
    ree = np.array([r["err"] for r in g["reslag"]]) / ex
    floor = 2e-4
    ok = bias > floor
    eb(ax, bt[ok], bias[ok], np.minimum(be[ok], bias[ok] * 0.999), "dropped", "exact − dropped (bias of the tangent term alone)", ls="none")
    okr = res > floor
    ax.errorbar(bt[okr] + 0.03, res[okr], yerr=np.minimum(ree[okr], res[okr] * 0.999), color=INK2, marker="x", ms=5, ls="none",
                elinewidth=1.0, label="residual term, measured as lagged product")
    ax.set_yscale("log")
    ax.set_ylim(floor, 1.0)
    ax.set_title(f"L = {L}, β = {b:g}", color=INK)
    if c == 0:
        ax.set_ylabel("fraction of exact value")
        h1, l1 = ax.get_legend_handles_labels()

    ax = axs[1, c]
    ax.axhspan(100 * (s["val"] - s["err"] - ex) / ex, 100 * (s["val"] + s["err"] - ex) / ex, color=MUTED, alpha=0.22, lw=0,
               label="standard ± 1σ")
    ax.axhline(0, color=INK, lw=0.8)
    for e, dx in (("dropped", -0.035), ("lagged", 0.0), ("walker", 0.035)):
        y = 100 * (np.array([r["val"] for r in g[e]]) - ex) / ex
        ye = 100 * np.array([r["err"] for r in g[e]]) / ex
        eb(ax, bt, y, ye, e, NAME[e], dx=dx, ls="none")
    ax.axvline(HEAD, color=AXIS, lw=0.8, zorder=0)
    ax.set_ylim(-YMAX, YMAX)
    ax.set_xlabel("horizon β T")
    ax.set_xticks([0.5, 1.0, 1.5, 2.0])
    if c == 0:
        ax.set_ylabel("(estimate − exact) / exact  [%]")
        h2, l2 = ax.get_legend_handles_labels()
        ax.annotate("headline", xy=(HEAD, YMAX * 0.97), xytext=(HEAD + 0.05, YMAX * 0.97), va="top", ha="left", color=INK2, fontsize=7.5)
fig.suptitle("Tangent estimators on HMC configurations: d⟨plaquette⟩/dβ at eps → 0 against the exact torus value", fontsize=10, x=0.01, ha="left")
fig.legend(h1, ["top row:  " + l1[0]] + l1[1:], loc="upper left", bbox_to_anchor=(0.01, 0.955), ncol=2, handlelength=1.2, columnspacing=1.4)
fig.legend(h2, ["bottom row:  " + l2[0]] + l2[1:], loc="upper left", bbox_to_anchor=(0.01, 0.915), ncol=4, handlelength=1.2, columnspacing=1.4)
fig.tight_layout(rect=(0, 0, 1, 0.89))
fig.savefig(f"{out}/g1h_estimators.{ext_}", **save_kw)
plt.close(fig)

# ------------------------------------------------------------------ figure 2: diagnostics
Lr, br = points[-1]
epss = sorted({r["eps"] for r in sel(pts, L=float(Lr), beta=br) if r["eps"] > 0})
e0 = epss[0]
fig, axs = plt.subplots(1, 4, figsize=(8.8, 3.3))

# (a) step-size dependence at the headline horizon
ax = axs[0]
sc = 1e3
ex = sel(ext, L=float(Lr), beta=br, est="lagged")[0]["exact"]
s = sel(pts, L=float(Lr), beta=br, est="standard")[0]
ax.errorbar([-0.03 * sc * epss[-1]], [s["val"]], yerr=[s["err"]], color=COL["standard"], marker=MRK["standard"], mec=SURF, mew=0.8, ms=6,
            elinewidth=1.1, ls="none", label=NAME["standard"])
for e, dx in (("lagged", -0.012 * epss[-1]), ("walker", 0.012 * epss[-1])):
    rows = sorted([r for r in sel(pts, L=float(Lr), beta=br, est=e) if abs(br * r["T"] - HEAD) < 1e-9], key=lambda r: r["eps"])
    x = np.array([r["eps"] for r in rows]); y = np.array([r["val"] for r in rows]); ye = np.array([r["err"] for r in rows])
    f = [r for r in sel(ext, L=float(Lr), beta=br, est=e) if abs(r["betaT"] - HEAD) < 1e-9][0]
    xx = np.array([0.0, x[-1] * 1.05])
    ax.plot(sc * xx, f["val"] + f["slope"] * xx, color=COL[e], lw=1.0)
    eb(ax, sc * x, y, ye, e, NAME[e], dx=sc * dx, ls="none")
    ax.errorbar([sc * dx], [f["val"]], yerr=[f["err"]], color=COL[e], marker=MRK[e], mfc=SURF, ms=6, elinewidth=1.1)
ax.axhline(ex, color=INK, lw=1.0, label="exact")
ax.set_xlabel("step size eps of the side run  [10$^{-3}$]")
ax.set_ylabel("d⟨plaquette⟩/dβ")
ax.set_xticks([0.0] + [sc * e for e in epss])
ax.set_xticklabels(["0"] + [f"{sc * e:g}" for e in epss])
ax.set_title("(a) eps → 0 at βT = 1", loc="left", fontsize=8.5)
hx, lx = ax.get_legend_handles_labels()

# (b) error against the number of configurations (values at eps → 0)
ax = axs[1]
for e, key in (("standard", "standard"), ("dropped", "dropped_ext"), ("lagged", "lagged_ext"), ("walker", "walker_ext")):
    rows = sorted(sel(scal, L=float(Lr), beta=br, est=key), key=lambda r: r["n_total"])
    n = np.array([r["n_total"] for r in rows]); er = np.array([r["err"] for r in rows])
    ax.plot(n, er, color=COL[e], marker=MRK[e], mec=SURF, mew=0.8, ms=6, label=NAME[e])
    ax.plot(n, er[-1] * np.sqrt(n[-1] / n), color=COL[e], lw=0.8, alpha=0.55)
ha, la = ax.get_legend_handles_labels()
ha = ha + [h for h, l in zip(hx, lx) if l == "exact"]; la = la + ["exact (panel a)"]
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("number of configurations N")
ax.set_ylabel("Γ-method error")
ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax.set_title("(b) error against N", loc="left", fontsize=8.5)

# (c) variance of one configuration against the horizon
ax = axs[2]
d = sorted(sel(diag, L=float(Lr), beta=br, eps=e0), key=lambda r: r["j"])
bt = np.array([br * r["T"] for r in d])
for e in ("dropped", "lagged", "walker"):
    ax.plot(bt, [r[f"var_{e}"] for r in d], color=COL[e], marker=MRK[e], mec=SURF, mew=0.8, ms=6, label=NAME[e])
ax.set_yscale("log")
ax.set_xlabel("horizon β T")
ax.set_ylabel("variance per configuration")
ax.set_xticks([0.5, 1.0, 1.5, 2.0])
ax.set_title("(c) variance against βT", loc="left", fontsize=8.5)

# (d) tail of the tangent term
ax = axs[3]
for k, j in enumerate([2, 4, 6, 8]):
    t = sorted(sel(tails, L=float(Lr), beta=br, j=float(j)), key=lambda r: r["x"])
    if not t:
        continue
    ax.plot([r["x"] for r in t], [r["ccdf"] for r in t], color=RAMP[k], lw=1.8, label=f"βT = {br * t[0]['T']:g}")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("x = |∇g·ζ$_T$|")
ax.set_ylabel("fraction of side runs above x")
ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax.set_title("(d) tail of ∇g·ζ$_T$", loc="left", fontsize=8.5)
ax.legend(loc="upper right", handlelength=1.0, fontsize=7.5, borderaxespad=0.1)

fig.suptitle(f"Diagnostics at L = {Lr}, β = {br:g}  (b: values at eps → 0, thin lines N$^{{-1/2}}$; c, d: smallest step size, eps = {e0:g})", fontsize=10, x=0.01, ha="left")
fig.legend(ha, la, loc="upper left", bbox_to_anchor=(0.01, 0.93), ncol=5, handlelength=1.2, columnspacing=1.4)
fig.tight_layout(rect=(0, 0, 1, 0.87), w_pad=0.6)
fig.savefig(f"{out}/g1h_diagnostics.{ext_}", **save_kw)
plt.close(fig)
print("wrote", f"{out}/g1h_estimators.{ext_}", "and", f"{out}/g1h_diagnostics.{ext_}")
