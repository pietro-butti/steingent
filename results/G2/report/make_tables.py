"""LaTeX table fragments for results/G2/report/g2_report.tex, from the csv files of the analyses (no number is typed by hand).

Run from the repository root:   python3 results/G2/report/make_tables.py
Writes results/G2/report/tab_*.tex. The G2a/G2b fragments are written only if the files g2a_prod_L<L>_b<β>_fit.csv exist.
"""
import csv, math, os

G2 = "results/G2"; OUT = f"{G2}/report"
POINTS_PHYS = [(2, 12), (4, 16), (8, 24), (16, 32)]
POINTS_VOL = [(4, 8), (4, 16), (4, 32), (4, 64)]


def fmt(v, e):
    if not (e > 0 and math.isfinite(e)):
        return f"{v:.3g}"
    d = max(0, 1 - math.floor(math.log10(e)))
    m = round(e * 10 ** d)
    if m >= 100:                       # 0.0996 -> (10) at one digit less
        d -= 1; m = round(e * 10 ** d)
    s = f"{v:.{d}f}({e:.{d}f})" if (d > 0 and e >= 1) else f"{v:.{d}f}({m})"       # 3.3(1.1), not 3.3(11)
    return s.replace("-", "$-$")


def pull(v):
    return f"${v:+.2f}$"


def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def write(name, lines):
    with open(f"{OUT}/{name}", "w") as f:
        f.write("\n".join(lines) + "\n")
    print("wrote", f"{OUT}/{name}")


# ---------------------------------------------------------------- bias check
B = [r for r in rows(f"{G2}/g2_bias_points.csv") if r["est"] == "walker" and r["nw"] == "4" and r["t"] == "2" and r["obs"] == "P"]
def bget(b, L, w, er):
    x = [r for r in B if float(r["beta"]) == b and int(r["L"]) == L and r["walker"] == w and r["eps_ratio"].startswith(er)]
    assert len(x) == 1
    return x[0]
lines = []
for b, L in POINTS_PHYS + [(4, 8), (4, 32), (4, 64)]:
    cells = []
    for w in ("smd", "hmc"):
        a = bget(b, L, w, "0.277"); c = bget(b, L, w, "0.369")
        pa = (float(a["val"]) - float(a["exact"])) / float(a["err"]); pc = (float(c["val"]) - float(c["exact"])) / float(c["err"])
        cells += [fmt(float(a["val"]), float(a["err"])), pull(pa), pull(pc)]
    lines.append(f"{b} & {L} & {float(bget(b, L, 'smd', '0.277')['exact']):.6g} & " + " & ".join(cells) + r" \\")
    if (b, L) == (16, 32):
        lines.append(r"\midrule")
write("tab_bias.tex", lines)

# ---------------------------------------------------------------- G2c
C = rows(f"{G2}/g2c_points.csv")
def cget(b, L, w, obs, est, t):
    nw = "4" if est == "walker" else "0"
    x = [r for r in C if float(r["beta"]) == b and int(r["L"]) == L and r["walker"] == w and r["obs"] == obs and r["est"] == est and r["t"] == str(t) and r["nw"] == nw]
    assert len(x) == 1
    return x[0]
def relbias(r):
    return fmt(100 * (float(r["val"]) - float(r["exact"])) / float(r["exact"]), 100 * float(r["err"]) / abs(float(r["exact"])))
ONAME = {"P": "plaquette", "W12": r"$W(1\times2)$", "W22": r"$W(2\times2)$"}
for tag, pts in (("vol", POINTS_VOL), ("phys", POINTS_PHYS)):
    lines = []
    for obs in ("P", "W22"):
        for k, (b, L) in enumerate(pts):
            w1 = cget(b, L, "smd", obs, "walker", 1); w2 = cget(b, L, "smd", obs, "walker", 2)
            d2 = cget(b, L, "smd", obs, "dropped", 2); d6 = cget(b, L, "smd", obs, "dropped", 6)
            lines.append(f"{ONAME[obs] if k == 0 else ''} & {b} & {L} & {fmt(float(w1['vr']), float(w1['dvr']))} & {fmt(float(w1['merit']), float(w1['dmerit']))} & "
                         f"{fmt(float(w2['vr']), float(w2['dvr']))} & {fmt(float(w2['merit']), float(w2['dmerit']))} & "
                         f"{fmt(float(d2['vr']), float(d2['dvr']))} & {relbias(d2)} & {fmt(float(d6['vr']), float(d6['dvr']))} & {fmt(float(d6['merit']), float(d6['dmerit']))} & {relbias(d6)}" + r" \\")
        if obs == "P":
            lines.append(r"\midrule")
    write(f"tab_g2c_{tag}.tex", lines)

# ---------------------------------------------------------------- G2a / G2b (after the production runs)
WALKERS = [("smd", "0.5", r"SMD $\gamma/\sqb=0.5$"), ("smd", "1", r"SMD $\gamma/\sqb=1$"), ("smd", "2", r"SMD $\gamma/\sqb=2$"), ("hmc", "1", r"HMC-like $\tau\sqb=1$")]
def point_tag(b, L):
    return f"prod_L{L}_b{b}"
if all(os.path.isfile(f"{G2}/g2a_{point_tag(b, L)}_fit.csv") for b, L in POINTS_PHYS):
    F = {(b, L): rows(f"{G2}/g2a_{point_tag(b, L)}_fit.csv") for b, L in POINTS_PHYS}
    K = {(b, L): rows(f"{G2}/g2a_{point_tag(b, L)}_cause.csv") for b, L in POINTS_PHYS}
    def fget(b, L, w, p, er, tang, t1, t2):
        x = [r for r in F[(b, L)] if r["walker"] == w and float(r["p"]) == float(p) and r["eps_ratio"].startswith(er) and r["tangent"] == tang
             and float(r["t1"]) == t1 and float(r["t2"]) == t2]
        assert len(x) == 1, (b, L, w, p, er, tang, t1, t2, len(x))
        return x[0]
    lines = []
    for w, p, name in WALKERS:
        for k, (b, L) in enumerate(POINTS_PHYS):
            g = fget(b, L, w, p, "0.277", "unforced", 3, 6); l = fget(b, L, w, p, "0.277", "unforced", 12, 20)
            h = fget(b, L, w, p, "0.277", "hplus", 3, 6); g3 = fget(b, L, w, p, "0.369", "unforced", 3, 6)
            neff = float(g["n_eff_end"]); flag = r"$^{\ast}$" if neff < 50 else ""
            f3 = r"$^{\ast}$" if float(g3["n_eff_end"]) < 50 else ""; fl = r"$^{\ast}$" if float(l["n_eff_end"]) < 50 else ""
            lines.append(f"{name if k == 0 else ''} & {b} & {L} & {fmt(float(g['gamma2']), float(g['d_gamma2']))}{flag} & {neff:.0f} & {fmt(float(g3['gamma2']), float(g3['d_gamma2']))}{f3} & "
                         f"{fmt(float(l['twoLambda']), float(l['d_twoLambda']))} & {fmt(float(l['median_rate']), float(l['d_median_rate']))} & "
                         f"{fmt(float(h['gamma2']), float(h['d_gamma2']))} & {fmt(float(l['gamma2']), float(l['d_gamma2']))}{fl}" + r" \\")
        if (w, p) != ("hmc", "1"):
            lines.append(r"\midrule")
    write("tab_g2a.tex", lines)
    # G2b (i): top 1 % against all at t = 6, SMD γ/sqrt(β) = 1 and HMC-like, eps/eps_max = 0.277
    lines = []
    for w, p, name in (WALKERS[1], WALKERS[3]):
        for k, (b, L) in enumerate(POINTS_PHYS):
            x = [r for r in K[(b, L)] if r["walker"] == w and float(r["p"]) == float(p) and r["eps_ratio"].startswith("0.277") and float(r["t"]) == 6]
            assert len(x) == 1
            c = x[0]
            lines.append(f"{name if k == 0 else ''} & {b} & {L} & {fmt(float(c['mincos_all']), float(c['d_mincos_all']))} & {fmt(float(c['mincos_top']), float(c['d_mincos_top']))} & "
                         f"{float(c['frac_neg_all']):.3f} & {float(c['frac_neg_top']):.3f} & {fmt(float(c['negavg_all']), float(c['d_negavg_all']))} & {fmt(float(c['negavg_top']), float(c['d_negavg_top']))} & "
                         f"{float(c['dQ_all']):.3f} & {float(c['dQ_top']):.3f}" + r" \\")
        if w == "smd":
            lines.append(r"\midrule")
    write("tab_g2b.tex", lines)
