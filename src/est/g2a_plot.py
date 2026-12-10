"""G2a: growth of the unforced tangent against the horizon, from the csv of g2a_analysis.jl.

Run from the repository root:
    python3 src/est/g2a_plot.py results/G2 pilot_L8_b2 "L = 8, β = 2 (pilot)" [g2 window T1,T2] [Lambda window T1,T2]

Four panels on a common time axis t = T sqrt(β), one line per walker (step size eps/eps_max = 0.277; the
values at 0.370 are the open markers):
  local rate of ln E|ζ|² (-> γ_2), local rate of E ln|ζ|² (-> 2Λ), N_eff = (Σ|ζ|²)²/Σ|ζ|⁴, Hill tail index of |ζ|².
The proposed fit windows are shaded. Writes g2a_<tag>.png. The numbers are in g2a_<tag>.md (table view).
"""
import csv, sys
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

outdir, tag, title = sys.argv[1], sys.argv[2], sys.argv[3]
win_g = tuple(float(x) for x in sys.argv[4].split(",")) if len(sys.argv) > 4 else None
win_l = tuple(float(x) for x in sys.argv[5].split(",")) if len(sys.argv) > 5 else None

SURFACE, TEXT, TEXT2, MUTED, GRID, AXIS = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
# categorical slots 1-4 in fixed order (validated: scripts/validate_palette.js, light surface); identity is also in the direct labels
SERIES = [("smd", 0.5, "SMD γ/√β = 0.5", "#2a78d6"), ("smd", 1.0, "SMD γ/√β = 1", "#eb6834"),
          ("smd", 2.0, "SMD γ/√β = 2", "#1baf7a"), ("hmc", 1.0, "HMC-like τ√β = 1", "#eda100")]

rows = defaultdict(list)
with open(f"{outdir}/g2a_{tag}_rates.csv") as f:
    for r in csv.DictReader(f):
        if r["tangent"] == "unforced":
            rows[(r["walker"], float(r["p"]), round(float(r["eps_ratio"]), 3))].append({k: float(v) for k, v in r.items() if k not in ("walker", "tangent")})
eps = sorted({k[2] for k in rows})

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": AXIS, "axes.labelcolor": TEXT2,
                     "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelcolor": TEXT2, "ytick.labelcolor": TEXT2,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
                     "savefig.facecolor": SURFACE})
fig, axs = plt.subplots(2, 2, figsize=(11, 7.2), sharex=True)
panels = [("g2_loc", "d_g2_loc", "local rate of ln E|ζ|²  (→ γ₂/√β)", False, win_g, "γ₂ fit window"),
          ("twoL_loc", "d_twoL_loc", "local rate of E ln|ζ|²  (→ 2Λ/√β)", False, win_l, "Λ fit window"),
          ("n_eff", None, "N_eff = (Σ|ζ|²)² / Σ|ζ|⁴", True, win_g, None),
          ("hill", "d_hill", "Hill tail index α of |ζ|²  (top 1 %)", False, win_g, None)]
for ax, (key, dkey, ylabel, logy, win, wlabel) in zip(axs.flat, panels):
    ax.grid(True, color=GRID, linewidth=0.6); ax.set_axisbelow(True)
    if win is not None:
        ax.axvspan(win[0], win[1], color="#e1e0d9", alpha=0.45, linewidth=0)
        if wlabel:
            ax.text((win[0] + win[1]) / 2, 0.97, wlabel, transform=ax.get_xaxis_transform(), ha="center", va="top", color=TEXT2, fontsize=8)
    ends = []
    for walker, p, label, col in SERIES:
        d = rows[(walker, p, eps[0])]
        t = [r["t"] for r in d][1:]; y = [r[key] for r in d][1:]          # the first horizon (transient) is off the scale
        if dkey:
            ax.errorbar(t, y, yerr=[r[dkey] for r in d][1:], color=col, linewidth=2, marker="o", markersize=4.5, markeredgecolor=SURFACE,
                        markeredgewidth=1, elinewidth=1, capsize=0, zorder=3)
        else:
            ax.plot(t, y, color=col, linewidth=2, marker="o", markersize=4.5, markeredgecolor=SURFACE, markeredgewidth=1, zorder=3)
        if len(eps) > 1:
            d2 = rows[(walker, p, eps[-1])]
            ax.plot([r["t"] for r in d2][1:], [r[key] for r in d2][1:], linestyle="none", marker="o", markersize=4.5, markerfacecolor=SURFACE,
                    markeredgecolor=col, markeredgewidth=1, zorder=2)
        ends.append((y[-1], label, col))
    if logy:
        ax.set_yscale("log"); ax.axhline(100, color=MUTED, linewidth=1, linestyle=(0, (4, 3)))
        ax.text(20.3, 100, "100", color=TEXT2, fontsize=8, va="center")
    if key == "hill":
        ax.axhline(1, color=MUTED, linewidth=1, linestyle=(0, (4, 3))); ax.text(20.3, 1, "α = 1", color=TEXT2, fontsize=8, va="center")
        ax.set_ylim(0, 4.2)
    if key == "g2_loc":
        ax.set_ylim(-2.2, 2.6); ax.axhline(0, color=AXIS, linewidth=1)
    if key == "twoL_loc":
        ax.set_ylim(-0.45, 1.1); ax.axhline(0, color=AXIS, linewidth=1)
    ax.set_ylabel(ylabel)
    ax.set_xlim(1.5, 20.2); ax.set_xticks(range(2, 21, 2))
    # direct labels in the first two panels (the legend names all four)
    if key == "twoL_loc":
        ends.sort()
        ys = [e[0] for e in ends]
        for i in range(1, len(ys)):                                    # keep the labels apart
            ys[i] = max(ys[i], ys[i - 1] + 0.075)
        for (y0, label, col), yl in zip(ends, ys):
            ax.text(20.45, yl, label, color=TEXT, fontsize=8, va="center", clip_on=False)
for ax in axs[1]:
    ax.set_xlabel("t = T √β")
handles = [plt.Line2D([], [], color=c, linewidth=2, marker="o", markersize=4.5, markeredgecolor=SURFACE, label=l) for _, _, l, c in SERIES]
if len(eps) > 1:
    handles.append(plt.Line2D([], [], color=MUTED, linestyle="none", marker="o", markersize=4.5, markerfacecolor=SURFACE, markeredgecolor=MUTED,
                              label=f"eps/eps_max = {eps[-1]:.3f} (lines: {eps[0]:.3f})"))
fig.legend(handles=handles, loc="upper center", ncol=5, frameon=False, bbox_to_anchor=(0.5, 0.945), labelcolor=TEXT, fontsize=8.5)
fig.suptitle(f"Unforced tangent, {title}: growth rates and reliability of the sample mean", color=TEXT, fontsize=11, x=0.5, y=0.985)
fig.subplots_adjust(left=0.07, right=0.87, top=0.89, bottom=0.08, wspace=0.42, hspace=0.12)
fig.savefig(f"{outdir}/g2a_{tag}.png", dpi=160)
print(f"wrote {outdir}/g2a_{tag}.png")
