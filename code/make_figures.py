"""figures/fig1_chain_vs_rocksdb.png and figures/fig2_decay_rate.png from data/ (no fitting anywhere).
Also writes results/fig_stats.txt with every number quoted in the figure captions."""
import json, math, sys, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import ROOT, DATA, RESULTS
FIG = ROOT / "figures"; FIG.mkdir(exist_ok=True)
plt.rcParams.update({"font.size": 15, "axes.titlesize": 18, "axes.labelsize": 16, "legend.fontsize": 13,
                     "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans"})
BLUE, RED, GREY = "#1f5fbf", "#d1481f", "#555555"
T = json.load(open(DATA / "targets.json"))["eps"]
CH = json.load(open(DATA / "chain_curves.json"))
TAB = json.load(open(DATA / "rocksdb_tables.json"))
stats = []; gaps = []

# ---------------- Figure 1 ----------------
fig, axes = plt.subplots(1, 2, figsize=(14, 8.0), dpi=170)
for ax, w in zip(axes, (128, 64)):
    for d, col, tname in ((0.5, BLUE, "kOneIn2_%d_nosmash"), (0.05, RED, "kOneIn20_%d_nosmash")):
        ch = sorted([c for c in CH if c["w"] == w and c["delta"] == d], key=lambda c: c["log2m"])
        ax.plot([c["log2m"] for c in ch], [c["eps_pct"] for c in ch], "-", color=col, lw=2.6, zorder=2)
        ms = sorted([r for r in T if r["w"] == w and r["smash"] == 0 and r["delta"] == d and r["log2m"] >= 10], key=lambda r: r["log2m"])
        k = [r["log2m"] for r in ms]; e = np.array([100 * r["eps_star"] for r in ms])
        lo = np.array([100 * r["eps_lo"] for r in ms]); hi = np.array([100 * r["eps_hi"] for r in ms])
        ax.errorbar(k, e, yerr=[e - lo, hi - e], fmt="o", ms=6.5, color=col, mfc="white", mew=1.8, capsize=3, lw=1.4, zorder=3)
        tab = TAB[tname % w]
        kt = [int(x) for x in tab if int(x) >= 10]
        ax.plot(kt, [100 * (2**x / tab[str(x)] - 1) for x in kt], "x", ms=9, mew=2.2, color="black", zorder=4)
        # stats: chain vs measured at the same (w, delta, m)
        cm = {c["log2m"]: c["eps_pct"] for c in ch}
        dev = [(r["log2m"], cm[r["log2m"]] - 100 * r["eps_star"], cm[r["log2m"]] >= 100 * r["eps_lo"] and cm[r["log2m"]] <= 100 * r["eps_hi"]) for r in ms if r["log2m"] in cm]
        big = [x for x in dev if x[0] >= 14]; gaps += [abs(x[1]) for x in big]
        tabdev = [abs(cm[x] - 100 * (2**x / tab[str(x)] - 1)) for x in kt if x in cm and x >= 14]
        stats.append(f"w={w} delta={d}: points={len(dev)}, chain inside sim 95% CI: {sum(x[2] for x in dev)}/{len(dev)}; "
                     f"m>=2^14: {sum(x[2] for x in big)}/{len(big)}, max|chain-sim|={max(abs(x[1]) for x in big):.3f}pp; "
                     f"max|chain-RocksDB table| (m>=2^14, <=2^17)={max(tabdev):.3f}pp")
    ax.set_title(f"w = {w}", loc="left", pad=8)
    ax.set_xlabel("k   (number of slots m = 2^k)"); ax.set_xlim(9.6, 24.6); ax.set_ylim(0, None)
    ax.set_xticks(range(10, 25, 2)); ax.grid(alpha=.25)
axes[0].set_ylabel("space overhead  ε = m/n − 1  (%)")
fig.suptitle("A zero-fit Markov chain reproduces RocksDB's Ribbon overhead tables", fontsize=21, x=0.5, y=0.985, fontweight="bold")
from matplotlib.lines import Line2D
h = [Line2D([], [], color=GREY, lw=2.6), Line2D([], [], color=GREY, marker="o", mfc="white", mew=1.8, ls="", ms=8),
     Line2D([], [], color="black", marker="x", mew=2.2, ls="", ms=9), Line2D([], [], color=BLUE, lw=6), Line2D([], [], color=RED, lw=6)]
fig.legend(h, ["Markov chain (no fitted parameters)", "bit-exact simulation, 95% CI", "RocksDB ribbon_config table",
               "construction fails 50% of the time", "construction fails 5% of the time"], loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.06), handlelength=1.6)
fig.text(0.5, 0.022, f"w = ribbon width in bits, smash off. For m ≥ 2^14 the chain is within {math.ceil(max(gaps)*100)/100:.2f} percentage points of the simulation at every plotted point.", ha="center", fontsize=13, color=GREY)
fig.subplots_adjust(left=0.07, right=0.985, top=0.89, bottom=0.30, wspace=0.12)
fig.savefig(FIG / "fig1_chain_vs_rocksdb.png"); plt.close(fig)

# ---------------- Figure 2 ----------------
D = json.load(open(DATA / "decay_fit.json"))
def theta_of_eps(e):
    lam = 1 / (1 + e); lo, hi = 1e-12, 30.0
    for _ in range(200):
        t = (lo + hi) / 2
        if lam * math.expm1(t) - t > 0: hi = t
        else: lo = t
    return t
eg = np.linspace(0.004, 0.8, 300); th = np.array([theta_of_eps(e) for e in eg])
fig, ax = plt.subplots(figsize=(11, 7.2), dpi=170)
ax.plot(eg, 2 * eg, ":", color=GREY, lw=2.6, label="naive 2ε")
ax.plot(eg, th, "--", color=BLUE, lw=2.0, alpha=.7, label="θ (Lundberg root)")
ax.plot(eg, np.minimum(th, math.log(2)), "-", color=BLUE, lw=3.2, label="min(θ, ln 2)")
xs = [1 / d["lam"] - 1 for d in D]; ks = [d["kappa_fit"] for d in D]; se = [d["kappa_se"] for d in D]
ax.errorbar(xs, ks, yerr=[1.0 * s for s in se], fmt="o", color=RED, ms=7.5, capsize=3, lw=1.5, label="measured decay rate ±1 s.e.")
ax.set_xlabel("overhead  ε = 1/λ − 1   (λ = n/(m−w+1))"); ax.set_ylabel("decay rate κ   (failure rate ∝ e^(−κ·w))")
ax.set_xlim(0, 0.8); ax.set_ylim(0, 1.0); ax.grid(alpha=.25)
ax.set_title("The decay rate is θ, not 2ε, and it saturates at ln 2", loc="left", pad=10, fontweight="bold")
ax.legend(loc="upper left", frameon=False)
ax.text(0.99, 0.04, "measured: queue model, κ fitted over w = 17–248", transform=ax.transAxes, ha="right", fontsize=12, color=GREY)
fig.tight_layout(); fig.savefig(FIG / "fig2_decay_rate.png"); plt.close(fig)
for d, x in zip(D, xs): stats.append(f"theta={d['theta_lundberg']:.2f} eps={x:.4f} kappa={d['kappa_fit']:.3f}+-{d['kappa_se']:.3f} min(theta,ln2)={min(d['theta_lundberg'], math.log(2)):.3f} 2eps={2*x:.3f}")
open(RESULTS / "fig_stats.txt", "w").write("\n".join(stats) + "\n"); print("\n".join(stats))
