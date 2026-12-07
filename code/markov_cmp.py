"""Chain vs bit-exact simulation (Poisson-free, fixed n), high precision. Needs data/markov/*.hist
(counts of N from code/sim_addtillfail: usage `sim W 0 log2m trials seed outfile`; w=64 k=10 seeds 4242 and 4243,
w=32 k=12 seed 99, w=16 k=10 seed 98, w=128 k=12 seed 97).  usage: python code/markov_cmp.py"""
import numpy as np, sys, os, math, json
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import DATA, RESULTS
from mychain import pfail_curve_fast   # independent implementation of the chain (full-circle FFT, exact fixed n)
cases=[('sim_w64_k10',64,10),('sim_w64_k10b',64,10),('sim_w32_k12',32,12),('sim_w16_k10',16,10),('sim_w128_k12',128,12)]
def load(f):
    a=np.loadtxt(DATA/'markov'/(f+'.hist'),dtype=np.int64); return a[:,0],a[:,1]
def job(c):
    f,w,lg=c; v,cnt=load(f); T=int(cnt.sum()); m=2**lg; res=[]
    cum=np.cumsum(cnt)
    def P_less(n): # P(N<n)
        i=np.searchsorted(v,n,side='left'); return (cum[i-1] if i>0 else 0)/T
    # n at the 0.1%, 1%, 5%, 20%, 50% quantiles of N
    ns=sorted(set(int(v[np.searchsorted(cum,q*T)]) for q in (0.001,0.01,0.05,0.2,0.5)))
    for n in ns:
        P=float(P_less(n)); se=math.sqrt(max(P*(1-P),1e-12)/T)
        Pc=pfail_curve_fast(w,m,n)(n)
        res.append(dict(file=f,w=w,log2m=lg,n=n,T=T,P_sim=P,se=se,P_chain=Pc,rel=(Pc/P-1) if P>0 else None,z=(Pc-P)/se))
    return res
if __name__=='__main__':
    with Pool(min(5,os.cpu_count())) as p: R=p.map(job,cases)
    R=[x for r in R for x in r]; json.dump(R,open(RESULTS/'markov_cmp.json','w'),indent=1)
    for x in R: print(f"w={x['w']:3d} m=2^{x['log2m']} n={x['n']:5d} T={x['T']} P_sim={x['P_sim']:.5f}+-{x['se']:.5f} P_chain={x['P_chain']:.5f} rel={x['rel']:+.4f} z={x['z']:+.2f}")
    z=np.array([x['z'] for x in R]); print(f"points={len(R)} max|z|={abs(z).max():.2f} sum z^2={float((z**2).sum()):.1f}")
