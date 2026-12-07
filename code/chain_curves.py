"""Chain predictions of eps*(m) for the headline figure -> data/chain_curves.json.
For w in {64,128}, delta in {0.5,0.05}, smash=0, m=2^10..2^24 (continuous n*, eps = m/n* - 1, in %)."""
import json, sys, os
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import DATA
from runA2 import solve
def job(a):
    w, d, k = a; m = 2**k
    return dict(w=w, delta=d, log2m=k, smash=0, eps_pct=100*(m/solve(w, m, 0, d)-1))
if __name__ == '__main__':
    jobs = [(w, d, k) for w in (64, 128) for d in (0.5, 0.05) for k in range(10, 25)]
    with Pool(int(os.environ.get('PROCS', '8'))) as p: out = p.map(job, jobs, chunksize=1)
    json.dump(out, open(DATA/'chain_curves.json', 'w'), indent=1); print(len(out), 'points')
