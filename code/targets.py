# Build TARGETS: measured eps* (quantiles of add-till-failure N) with exact order-statistic 95% CIs,
# and measured P_fail at RocksDB's configured n (tables for 2^<=17, GetFactorForLarge beyond) with Clopper-Pearson CIs.
# All numbers here are NUMERICAL (bit-exact reimplementation of RocksDB standard Ribbon, ResultRow=uint8, xxh-free splitmix keys).
import numpy as np, json, glob, re, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import DATA
RAW=DATA/'raw'/'addtillfail_N'   # extract data/raw/addtillfail_N.tar.gz here first
from scipy.stats import binom, beta
R=json.load(open(DATA/'rocksdb_tables.json'))
FPP={128:0.0038,64:0.0083}
DEL=[0.5,0.2,0.1,0.05,0.01,0.001]
NAME={0.5:'kOneIn2',0.05:'kOneIn20',0.001:'kOneIn1000'}
def rocks_n(delta,w,s,k):
    if delta not in NAME or w not in FPP: return None
    t=R.get(f"{NAME[delta]}_{w}_{'smash' if s else 'nosmash'}")
    if t is None: return None
    if k<=17: return t.get(str(k))
    fin=2**17/t['17']; base=fin-17*FPP[w]; return 2**k/(base+k*FPP[w])
def cp(x,T):
    lo=beta.ppf(0.025,x,T-x+1) if x>0 else 0.0; hi=beta.ppf(0.975,x+1,T-x) if x<T else 1.0; return lo,hi
rows=[];prows=[]
for f in sorted(glob.glob(str(RAW/'w*_s*_k*.txt'))):
    w,s,k=map(int,re.findall(r'w(\d+)_s(\d)_k(\d+)',f)[0])
    N=np.sort(np.loadtxt(f,ndmin=1)); T=len(N)
    if T==0: continue
    m=2**k
    for d in DEL:
        if T*d<10: continue
        q=N[int(np.floor(d*T))] if int(np.floor(d*T))<T else N[-1]
        lo_i=max(int(binom.ppf(0.025,T,d))-1,0); hi_i=min(int(binom.ppf(0.975,T,d)),T-1)
        nlo,nhi=N[lo_i],N[hi_i]
        rows.append(dict(w=w,smash=s,log2m=k,delta=d,T=T,n_star=float(q),n_lo=float(nlo),n_hi=float(nhi),
            eps_star=m/q-1,eps_lo=m/nhi-1,eps_hi=m/nlo-1,lam=q/(m-w+1)))
        rn=rocks_n(d,w,s,k)
        if rn:
            x=int((N<int(rn)).sum()); lo,hi=cp(x,T)
            prows.append(dict(w=w,smash=s,log2m=k,delta_nominal=d,src='table' if k<=17 else 'GetFactorForLarge',
                n_rocks=rn,eps_rocks=m/rn-1,T=T,P_fail=x/T,P_lo=lo,P_hi=hi,eps_meas=m/q-1))
json.dump(dict(eps=rows,pfail=prows),open(DATA/'targets.json','w'),indent=1)
import csv
for name,rr in [('targets_eps.csv',rows),('targets_pfail_at_rocksdb_n.csv',prows)]:
    with open(DATA/name,'w') as fh:
        wr=csv.DictWriter(fh,fieldnames=list(rr[0].keys())); wr.writeheader(); wr.writerows(rr)
print(len(rows),len(prows))
for p in prows:
    if p['log2m']>=16: print(p['w'],p['smash'],p['log2m'],p['delta_nominal'],p['src'],'eps_rocks=%.4f eps_meas=%.4f Pfail=%.4f [%.4f,%.4f]'%(p['eps_rocks'],p['eps_meas'],p['P_fail'],p['P_lo'],p['P_hi']))
