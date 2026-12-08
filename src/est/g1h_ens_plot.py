# Monte Carlo history of the HMC ensembles (from ens_history.csv written by g1h_ensembles.jl).
#
# Run from the repository root:
#     python3 src/est/g1h_ens_plot.py results/G1/hmc [pdf]
#
# Writes ens_history.png (or .pdf): plaquette and topological charge of the first 400 stored configurations
# of the first seed of each ensemble, with the exact plaquette.

import csv
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = sys.argv[1] if len(sys.argv) > 1 else "results/G1/hmc"
ext = sys.argv[2] if len(sys.argv) > 2 else "png"
SURF, INK, INK2, MUTED, GRID, AXIS, BLUE = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#2a78d6"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.5, "axes.titlesize": 9, "axes.labelsize": 8.5,
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "axes.edgecolor": AXIS, "axes.linewidth": 0.8, "axes.labelcolor": INK2, "text.color": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelcolor": INK2, "ytick.labelcolor": INK2,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "grid.linestyle": "-",
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "legend.fontsize": 8,
})

with open(f"{out}/ens_history.csv") as f:
    hist = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
with open(f"{out}/ens_obs.csv") as f:
    obs = list(csv.DictReader(f))
points = sorted({(int(r["L"]), r["beta"]) for r in hist})

fig, axs = plt.subplots(2, len(points), figsize=(2.2 * len(points), 3.3), sharex=True, squeeze=False,
                        gridspec_kw={"height_ratios": [1.5, 1]})
for c, (L, b) in enumerate(points):
    h = [r for r in hist if int(r["L"]) == L and r["beta"] == b]
    x = [r["traj"] for r in h]
    exact = [float(r["exact"]) for r in obs if int(float(r["L"])) == L and float(r["beta"]) == b and r["name"] == "plaquette"][0]
    ax = axs[0, c]
    ax.plot(x, [r["plaq"] for r in h], color=BLUE, lw=0.7)
    ax.axhline(exact, color=INK, lw=1.0, label="exact")
    ax.set_title(f"L = {L}, β = {b:g}  (seed {int(h[0]['seed'])})", color=INK)
    if c == 0:
        ax.set_ylabel("plaquette")
        ax.legend(loc="lower right", handlelength=1.2, borderaxespad=0.1)
    ax = axs[1, c]
    ax.plot(x, [r["Q"] for r in h], color=BLUE, lw=0.7, drawstyle="steps-mid")
    ax.set_xlabel("trajectory")
    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True, nbins=5))
    if c == 0:
        ax.set_ylabel("charge Q")
fig.tight_layout(w_pad=0.8, h_pad=0.4)
fig.savefig(f"{out}/ens_history.{ext}", **({"dpi": 200} if ext == "png" else {}))
print("wrote", f"{out}/ens_history.{ext}")
