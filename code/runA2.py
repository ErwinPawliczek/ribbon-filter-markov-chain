"""Score the fixed-n chain against Table A (data/targets.json): predicted eps* per cell.
usage: python code/runA2.py [--full | --subset N] [--procs P] [--out results/chainA.pkl]
The default subset (seed 7: 48 cells with m>=2^14, 16 with m<2^14 and w>=64, 8 with m<2^14 and w<64) is what was
used for the numbers in the README; --full runs all 692 cells (hours on 8 cores)."""
import sys, math, pickle, random, argparse
from multiprocessing import Pool
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parent))
from paths import RESULTS, load_table_a
from rchain2 import pfail

def solve(w, m, s, d):
    t = math.log(-math.log(1 - d))
    def g(n):
        P = min(max(pfail(w, m, n, s), 1e-14), 1 - 1e-16)
        return math.log(-math.log1p(-P)) - t
    n0 = m/1.05 if w >= 64 else m/1.3 if w == 32 else m/20
    a = n0; ga = g(a); step = 1.03
    b = a*step if ga < 0 else a/step; gb = g(b)
    it = 0
    while ga*gb > 0 and it < 60:
        a, ga = b, gb; b = b*step if ga < 0 else b/step; b = min(b, m*0.9999); gb = g(b)
        step = step**1.5 if step < 1.5 else step; it += 1
    for _ in range(30):
        c = (a*gb - b*ga)/(gb - ga); gc = g(c)
        if abs(gc) < 1e-4 or abs(b-a) < 0.05: return c
        if gc*gb < 0: a, ga = b, gb
        else: ga /= 2
        b, gb = c, gc
    return c

def job(r):
    w, s, k, T, d, e, lo, hi = r; m = 2**k
    try: nc = solve(w, m, s, d)
    except Exception: return r + (float('nan'), float('nan'))
    qi = math.ceil(nc) - 1
    return r + (100*(m/nc-1), 100*(m/qi-1) if qi > 0 else float('nan'))

def subset(rows):
    random.seed(7)
    big = [r for r in rows if r[2] >= 14]
    small = [r for r in rows if r[2] < 14 and r[0] >= 64]
    tiny = [r for r in rows if r[2] < 14 and r[0] < 64]
    return random.sample(big, 48) + random.sample(small, 16) + random.sample(tiny, 8)

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--full', action='store_true'); ap.add_argument('--procs', type=int, default=8)
    ap.add_argument('--out', default=str(RESULTS/'chainA.pkl'))
    a = ap.parse_args()
    rows = load_table_a()
    if not a.full: rows = subset(rows)
    with Pool(a.procs) as p: out = p.map(job, rows, chunksize=1)
    pickle.dump(out, open(a.out, 'wb')); print('wrote', a.out, len(out), 'cells')
