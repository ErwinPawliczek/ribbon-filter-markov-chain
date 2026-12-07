"""Count chain predictions inside the measured 95% CI. usage: python code/score.py results/chainA.pkl
Reports two counts: 'strict' (predicted eps* inside [lo,hi]) and 'widened' (CI widened by 1 key,
the allowance Erwin's original script used; one key is ~0.006pp at m=2^14 but 0.4-2.5pp at m=2^6..2^8)."""
import pickle, math, sys
from collections import defaultdict
out = pickle.load(open(sys.argv[1], 'rb'))
agg = defaultdict(lambda: [0, 0, 0, 0.0, 0.0])
for (w, s, k, T, d, e, lo, hi, ec, ei) in out:
    if math.isnan(ec): continue
    m = 2**k; gran = 100*m/((m/(1+lo/100))**2)
    widened = (lo-gran <= ec <= hi+gran); strict = (lo <= ec <= hi)
    a = agg[(w, s, 'm>=2^14' if k >= 14 else 'm<2^14')]
    a[0] += 1; a[1] += strict; a[2] += widened; a[3] = max(a[3], abs(ec-e)); a[4] += ec-e
tot = defaultdict(lambda: [0, 0, 0])
for key in sorted(agg):
    n, st, wd, mx, sm = agg[key]
    print(f"w={key[0]:3d} smash={key[1]} {key[2]:8s} cells={n:3d} strict={st:3d} widened={wd:3d} max|dev|={mx:7.3f}pp mean dev={sm/n:+.3f}pp")
    for j, v in enumerate((n, st, wd)): tot[key[2]][j] += v
for g, (n, st, wd) in tot.items(): print(f"TOTAL {g}: cells={n} strict-inside={st} widened-inside={wd}")
