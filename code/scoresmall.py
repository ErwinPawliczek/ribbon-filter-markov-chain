import pickle,math,sys,os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import RESULTS, load_table_a
rows=load_table_a()
curves={(w,s,k):c for (w,s,k,c) in pickle.load(open(RESULTS/'smallcurves.pkl','rb'))}
from collections import defaultdict
agg=defaultdict(lambda:[0,0,0.0]); miss=[]
for (w,s,k,T,d,e,lo,hi) in rows:
    if k>=14: continue
    c=curves.get((w,s,k)); m=2**k
    if not c: continue
    ks=sorted(c)
    # delta-quantile of N: smallest q with P(N<=q)=Pfail(q+1)>=d
    q=None
    for n in ks:
        if c[n]>=d: q=n-1; break
    if q is None or q<ks[0]: agg[(w,s)][0]+=1; miss.append((w,s,k,d,e,'out-of-range')); continue
    ec=100*(m/q-1)
    # CI is on integer n*, allow +-1 key granularity
    g=100*m/q**2
    ok=lo-g-1e-9<=ec<=hi+g+1e-9
    a=agg[(w,s)]; a[0]+=1; a[1]+=ok; a[2]=max(a[2],abs(ec-e))
    if not ok: miss.append((w,s,k,d,e,lo,hi,round(ec,3)))
tot=sum(a[0] for a in agg.values()); ins=sum(a[1] for a in agg.values())
for key in sorted(agg): print(key,agg[key][:2],f"max|dev|={agg[key][2]:.3f}")
print("TOTAL",ins,"/",tot)
for x in miss: print("miss",x)
