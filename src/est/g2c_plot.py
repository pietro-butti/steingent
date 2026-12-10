"""G2c: variance ratio and merit of the tangent estimators against the volume (β = 4) or against β (fixed physical size).

Run from the repository root:
    python3 src/est/g2c_plot.py results/G2 volume      # g2c_volume_smd.png, g2c_volume_hmc.png   (β = 4, L = 8, 16, 32, 64)
    python3 src/est/g2c_plot.py results/G2 beta        # g2c_beta_smd.png, g2c_beta_hmc.png       ((β, L) = (2,12), (4,16), (8,24), (16,32))

Input: g2c_points.csv of g2c_analysis.jl. One figure per walker. Columns: mean plaquette, W(1x2), W(2x2).
Rows: variance ratio and merit of the walker average (N_w = 4), variance ratio and merit of "dropped".
One line per horizon t = T sqrt(β) (ordinal ramp, light = short). Dashed line: 1 (break-even against the standard estimator
on every trajectory). "Dropped" is biased: open markers where its value is more than 2 sigma from exact.
The numbers are in g2c_table.md (table view).
"""
import csv, sys
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

outdir, scan = sys.argv[1], sys.argv[2]
SURFACE, TEXT, TEXT2, MUTED, GRID, AXIS = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
RAMP = {1: "#86b6ef", 2: "#5598e7", 3: "#2a78d6", 4: "#1c5cab", 6: "#0d366b"}     # blue ramp, steps 250-700 (validated, --ordinal)
OBS = [("P", "mean plaquette"), ("W12", "W(1×2)"), ("W22", "W(2×2)")]
ROWS = [("walker", "vr", "dvr", "walker average: variance ratio"), ("walker", "merit", "dmerit", "walker average: merit"),
        ("dropped", "vr", "dvr", "dropped: variance ratio"), ("dropped", "merit", "dmerit", "dropped: merit")]
POINTS = [(4.0, 8), (4.0, 16), (4.0, 32), (4.0, 64)] if scan == "volume" else [(2.0, 12), (4.0, 16), (8.0, 24), (16.0, 32)]

rows = []
with open(f"{outdir}/g2c_points.csv") as f:
    for r in csv.DictReader(f):
        if r["est"] in ("dropped", "walker"):
            rows.append(r)
nwmax = max(int(r["nw"]) for r in rows)
data = defaultdict(dict)
for r in rows:
    if r["est"] == "walker" and int(r["nw"]) != nwmax:
        continue
    key = (r["walker"], r["obs"], r["est"], int(r["t"]))
    data[key][(float(r["beta"]), int(r["L"]))] = {k: float(r[k]) for k in ("vr", "dvr", "merit", "dmerit", "val", "err", "exact")}

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": AXIS, "axes.labelcolor": TEXT2,
                     "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelcolor": TEXT2, "ytick.labelcolor": TEXT2,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
                     "savefig.facecolor": SURFACE})
for walker, wlabel in (("smd", "SMD walker, γ/√β = 1"), ("hmc", "HMC-like walker, τ√β = 1")):
    fig, axs = plt.subplots(4, 3, figsize=(11, 11.5), sharex=True, sharey="row")
    xs = [L * L for _, L in POINTS] if scan == "volume" else [b for b, _ in POINTS]
    for i, (est, key, dkey, rlabel) in enumerate(ROWS):
        for j, (obs, olabel) in enumerate(OBS):
            ax = axs[i, j]
            ax.grid(True, color=GRID, linewidth=0.6); ax.set_axisbelow(True)
            ax.set_xscale("log", base=2); ax.set_yscale("log")
            ax.axhline(1, color=MUTED, linewidth=1, linestyle=(0, (4, 3)))
            for t, col in RAMP.items():
                d = data.get((walker, obs, est, t), {})
                pts = [(x, d[p]) for x, p in zip(xs, POINTS) if p in d and d[p][key] > 0]
                if not pts:
                    continue
                X = [x for x, _ in pts]; Y = [v[key] for _, v in pts]; E = [v[dkey] for _, v in pts]
                ax.errorbar(X, Y, yerr=E, color=col, linewidth=2, elinewidth=1, capsize=0, zorder=3)
                biased = [est == "dropped" and abs(v["val"] - v["exact"]) > 2 * v["err"] for _, v in pts]
                for x, y, b in zip(X, Y, biased):
                    ax.plot([x], [y], marker="o", markersize=5.5, markerfacecolor=SURFACE if b else col, markeredgecolor=col if b else SURFACE,
                            markeredgewidth=1.2 if b else 1, zorder=4)
                if j == 2 and est == "dropped" and scan == "volume":          # the walker-average lines lie too close for direct labels: the legend names them
                    ax.text(X[-1] * 1.18, Y[-1], f"t = {t}", color=TEXT, fontsize=8, va="center", clip_on=False)
            if i == 0:
                ax.set_title(olabel, color=TEXT, fontsize=10)
            if j == 0:
                ax.set_ylabel(rlabel)
            ax.set_xticks(xs)
            ax.set_xticklabels([f"{L}²" for _, L in POINTS] if scan == "volume" else [f"β={b:g}\nL={L}" for b, L in POINTS])
    for ax in axs[3]:
        ax.set_xlabel("volume V = L²  (β = 4)" if scan == "volume" else "fixed physical size L/√β ≈ 8")
    handles = [plt.Line2D([], [], color=c, linewidth=2, marker="o", markersize=5.5, markeredgecolor=SURFACE, label=f"t = T√β = {t}") for t, c in RAMP.items()]
    handles.append(plt.Line2D([], [], color=MUTED, linestyle="none", marker="o", markersize=5.5, markerfacecolor=SURFACE, markeredgecolor=MUTED,
                              label="dropped: value more than 2σ from exact (biased)"))
    handles.append(plt.Line2D([], [], color=MUTED, linewidth=1, linestyle=(0, (4, 3)), label="1 = standard estimator on every trajectory"))
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 0.962), labelcolor=TEXT, fontsize=8.5)
    what = "against the volume at β = 4" if scan == "volume" else "at fixed physical size"
    fig.suptitle(f"G2c, {wlabel}: variance ratio and merit of the tangent estimators {what} (N_w = {nwmax})", color=TEXT, fontsize=11, y=0.985)
    fig.subplots_adjust(left=0.08, right=0.93, top=0.90, bottom=0.06, wspace=0.08, hspace=0.12)
    name = f"{outdir}/g2c_{scan}_{walker}.png"
    fig.savefig(name, dpi=150)
    print("wrote", name)
