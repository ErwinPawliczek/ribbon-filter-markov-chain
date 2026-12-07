"""Closed form (closed2.eps_star, fitted-G version) vs RocksDB's GetFactorForLarge extrapolation, and the cost per doubling.
-> results/extrapolate.txt.  Everything beyond the measured 2^26 is extrapolation."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import DATA
from closed2 import eps_star
TAB = json.load(open(DATA/'rocksdb_tables.json')); FPP = {128: 0.0038, 64: 0.0083}
NAME = {0.5: 'kOneIn2', 0.05: 'kOneIn20', 0.001: 'kOneIn1000'}
def rocks_eps(w, d, s, k):
    t = TAB[f"{NAME[d]}_{w}_{'smash' if s else 'nosmash'}"]
    base = 2**17/t['17'] - 17*FPP[w]
    return 100*(base + k*FPP[w] - 1)
print("== eps*(2^30), closed form minus RocksDB GetFactorForLarge (percentage points) ==")
diffs = []
for w in (128, 64):
    for d in (0.5, 0.05, 0.001):
        for s in (0, 1):
            c = eps_star(2**30, w, d, s); r = rocks_eps(w, d, s, 30); diffs.append(c - r)
            print(f"w={w:3d} delta={d:<6} smash={s}: closed form {c:7.3f}%  RocksDB {r:7.3f}%  diff {c-r:+.3f}pp")
print(f"range of diff: {min(diffs):+.3f} .. {max(diffs):+.3f} pp")
print("\n== cost per doubling, eps*(2^(k+1)) - eps*(2^k), in percentage points (smash=0), vs RocksDB GetFactorPerPow2 ==")
for w in (128, 64):
    for d in (0.5, 0.001):
        row = [eps_star(2**(k+1), w, d, 0) - eps_star(2**k, w, d, 0) for k in (20, 24, 28)]
        print(f"w={w:3d} delta={d:<6} 2^20: {row[0]:.4f}  2^24: {row[1]:.4f}  2^28: {row[2]:.4f}   RocksDB GetFactorPerPow2 = {100*FPP[w]:.2f}pp")
