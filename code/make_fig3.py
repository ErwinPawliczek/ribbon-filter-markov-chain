"""figures/fig3_large_filters.png: measured eps* up to 2^30 vs the chain, the closed form and RocksDB's rule.
Inputs: data/targets.json (m <= 2^26), results/large_m.json (2^27..2^30), data/large/curves.json, data/rocksdb_tables.json."""
import json, sys, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import ROOT, DATA, RESULTS
plt.rcParams.update({"font.size": 14, "axes.titlesize": 16, "axes.labelsize": 15, "legend.fontsize": 12,
                     "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans"})
BLUE, RED = "#1f5fbf", "#d1481f"
T = json.load(open(DATA/"targets.json"))["eps"]
LM = [r for r in json.load(open(RESULTS/"large_m.json")) if "eps_meas" in r]
CU = json.load(open(DATA/"large"/"curves.json"))
TAB = json.load(open(DATA/"rocksdb_tables.json")); FPP = {128: 0.0038, 64: 0.0083}
def rocks_eps(w, d, k):  # RocksDB GetNumToAdd(2^k), smash off (tables to 2^17, GetFactorForLarge beyond), percent
    t = TAB[f"{'kOneIn2' if d == 0.5 else 'kOneIn20'}_{w}_nosmash"]
    if k <= 17: return 100*(2**k/t[str(k)] - 1)
    base = 2**17/t["17"] - 17*FPP[w]; n = int(2**k/(base + k*FPP[w])); return 100*(2**k/n - 1)
fig, axes = plt.subplots(2, 2, figsize=(14, 10), dpi=160, sharex=True, gridspec_kw={"height_ratios": [1.25, 1]})
for j, w in enumerate((128, 64)):
    top, bot = axes[0, j], axes[1, j]
    for d, col, lab in ((0.5, BLUE, "fails 50% of the time"), (0.05, RED, "fails 5% of the time")):
        cu = sorted([c for c in CU if c["w"] == w and c["delta"] == d], key=lambda c: c["log2m"])
        k = np.array([c["log2m"] for c in cu]); ec = np.array([c["eps_chain"] for c in cu])
        er = np.array([rocks_eps(w, d, x) for x in k])
        kc = np.array([c["log2m"] for c in cu if c["eps_closed"] is not None]); ecl = np.array([c["eps_closed"] for c in cu if c["eps_closed"] is not None])
        top.plot(k, ec, "-", color=col, lw=2.4, label=f"chain, {lab}")
        top.plot(kc, ecl, ":", color=col, lw=2.0)
        top.plot(k, er, "--", color="black", lw=1.3, alpha=0.75)
        bot.plot(k, ec - er, "-", color=col, lw=2.4); bot.plot(kc, ecl - np.array([rocks_eps(w, d, x) for x in kc]), ":", color=col, lw=2.0)
        ms = [(r["log2m"], 100*r["eps_star"], 100*r["eps_lo"], 100*r["eps_hi"]) for r in T if r["w"] == w and r["smash"] == 0 and r["delta"] == d and r["log2m"] >= 14]
        ms += [(r["log2m"], r["eps_meas"], r["eps_lo"], r["eps_hi"]) for r in LM if r["w"] == w and r["delta"] == d]
        ms.sort()
        for ax, off in ((top, 0), (bot, 1)):
            for (x, e, lo, hi) in ms:
                ref = rocks_eps(w, d, x) if off else 0
                new = x >= 27
                ax.errorbar([x], [e - ref], yerr=[[e - lo], [hi - e]], fmt="s" if new else "o", ms=7 if new else 6, color=col,
                            mfc=col if new else "white", mew=1.8, capsize=3, lw=1.4)
    bot.axhline(0, color="black", ls="--", lw=1.3, alpha=0.75)
    for ax in (top, bot): ax.axvspan(26.5, 30.5, color="#f0f0f0", zorder=0)
    top.set_title(f"w = {w}", loc="left"); top.set_ylabel("overhead ε* (%)")
    bot.set_ylabel("ε* minus RocksDB's rule (pp)"); bot.set_xlabel("k   (number of slots m = 2^k)")
    bot.set_xlim(13.6, 30.4)
    if w == 64:   # w = 64, m = 2^30, delta = 0.5: only 30 trials, measured median above both predictors
        u = [r for r in LM if r["w"] == 64 and r["log2m"] == 30 and r["delta"] == 0.5]
        if u:
            bot.annotate("w=64, 2^30: 30 trials,\nunresolved", xy=(30, u[0]["eps_meas"] - rocks_eps(64, 0.5, 30)),
                         xytext=(26.2, 0.62), fontsize=11, color="#333", ha="center",
                         arrowprops=dict(arrowstyle="->", color="#333", lw=1.0))
    top.text(28.5, 0.04, "new runs\n2^27–2^30", transform=top.get_xaxis_transform(), ha="center", fontsize=11, color="#444")
from matplotlib.lines import Line2D
h = [Line2D([], [], color=BLUE, lw=2.4), Line2D([], [], color=RED, lw=2.4), Line2D([], [], color="grey", ls=":", lw=2),
     Line2D([], [], color="black", ls="--", lw=1.3), Line2D([], [], color="grey", marker="o", mfc="white", ls=""),
     Line2D([], [], color="grey", marker="s", ls="")]
fig.legend(h, ["chain, fails 50% of the time", "chain, fails 5% of the time", "closed form", "RocksDB's rule (tables, then GetFactorForLarge)",
               "bit-exact sim, 95% CI", "bit-exact sim, new large runs"], loc="lower center", ncol=3, frameon=False)
fig.suptitle("Large filters: chain, closed form and RocksDB's rule vs measurement up to 2^30 slots", fontsize=17, x=0.02, ha="left")
fig.tight_layout(rect=(0, 0.08, 1, 0.96))
fig.savefig(ROOT/"figures"/"fig3_large_filters.png"); print("wrote figures/fig3_large_filters.png")
