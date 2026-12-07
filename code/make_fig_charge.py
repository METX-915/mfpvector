"""Fig 3 (charge-model sensitivity of the short-range Coulomb term). Usage: make_fig_charge.py data/charge_model/charge_sensitivity_3models.csv outdir"""
import sys, pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
src, out = sys.argv[1], sys.argv[2]
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans", "pdf.fonttype": 42, "ps.fonttype": 42})
d = pd.read_csv(src)
P = ["PTFE", "ECTFE", "PVDF", "PE"]; C = ["PFOA", "PFBS", "GenX", "FTOH62"]; CN = {"PFOA": "PFOA", "PFBS": "PFBS", "GenX": "GenX", "FTOH62": "6:2 FTOH"}
M = [("am1bcc", "AM1-BCC (as simulated)", "#0072B2", "o"), ("gasteiger", "Gasteiger–Marsili", "#009E73", "s"), ("mmff94", "MMFF94", "#D55E00", "^")]
fig, (a, b) = plt.subplots(1, 2, figsize=(10.2, 4.0), gridspec_kw={"width_ratios": [2.3, 1]})
x = 0; ticks = []; labs = []; bounds = []
for p in P:
    x0 = x
    for c in C:
        s = d[(d.polymer == p) & (d.pfas == c)]
        if s.empty: continue
        for k, (m, lab, col, mk) in enumerate(M):
            v = s[s.model == m].coul
            a.errorbar(x + (k - 1) * 0.22, v.mean(), yerr=v.sem(), fmt=mk, color=col, ms=5.5, capsize=2, lw=1, label=lab if (p == "PTFE" and c == "PFBS") else None)
        ticks.append(x); labs.append(CN[c]); x += 1
    bounds.append((x0, x - 1, p)); x += 0.6
a.axhline(0, color="#555", lw=0.8, ls="--")
a.set_xticks(ticks); a.set_xticklabels(labs, rotation=45, ha="right", fontsize=8.5)
ymax = a.get_ylim()[1]
for x0, x1, p in bounds:
    a.text((x0 + x1) / 2, ymax * 1.02, p, ha="center", va="bottom", fontweight="bold")
    a.axvspan(x0 - 0.45, x1 + 0.45, color="#f2f2f2", zorder=0)
a.set_ylabel("Short-range Coulomb term (kJ mol$^{-1}$)"); a.legend(frameon=False, fontsize=8.5, loc="upper right")
a.text(-0.08, 1.08, "(a)", transform=a.transAxes, fontweight="bold", fontsize=11)
blk = d[d.pfas.isin(["PFBS", "GenX", "FTOH62"])]
w = 0.26
for k, (m, lab, col, mk) in enumerate(M):
    cm = blk[blk.model == m].groupby(["polymer", "pfas"]).ie.mean().unstack()
    mean = cm.mean(axis=1).reindex(P); sem = cm.sem(axis=1).reindex(P)
    b.bar(np.arange(4) + (k - 1) * w, mean, w, yerr=sem, color=col, capsize=2, error_kw={"lw": 1})
b.set_xticks(range(4)); b.set_xticklabels(P); b.axhline(0, color="#555", lw=0.8)
b.set_ylabel("Total interaction energy (kJ mol$^{-1}$)")
b.text(-0.3, 1.08, "(b)", transform=b.transAxes, fontweight="bold", fontsize=11)
fig.tight_layout(); fig.savefig(f"{out}/Fig3.pdf"); fig.savefig(f"{out}/Fig3_preview.png", dpi=110); print("ok")
