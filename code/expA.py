# Experiment A: decay exponent of the per-column failure-cluster rate in the queue model.
# For each theta, several w; m chosen so r*m ~ 1. Output: theta, lam, w, m, n, trials, P_success.
import numpy as np, subprocess, json, math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import ROOT, DATA
out=[]
def run(w,lg,n,T,seed):
    s=subprocess.run([str(ROOT/'code'/'qmodel'),str(w),str(lg),str(n),str(T),str(seed),'64'],capture_output=True,text=True).stdout
    return float(s.split('P_success=')[1].split()[0])
G0=lambda t: math.prod((1-2.0**-r)/(1-2.0**-r*math.exp(t)) for r in range(1,60)) if t<math.log(2) else 50
thetas=[0.04,0.07,0.1,0.15,0.2,0.3,0.4,0.5,0.6,0.7,0.8,1.0]
seed=1
for th in thetas:
    lam=th/math.expm1(th)
    for lg in [14,16,18,20,22,24]:
        m=2**lg
        # choose w so that predicted r*m ~ 0.7
        kap=min(th,math.log(2))
        g=G0(th) if th<0.65 else 20
        w=int(round(math.log(m*(th*th/2)*g/0.7)/kap))
        if w<8 or w>400: continue
        n=int(round(lam*(m-w+1)))
        T=600 if lg<=20 else 200
        seed+=1; P=run(w,lg,n,T,seed)
        r=-math.log(max(P,1e-9))/(m-w+1) if P<1 else float('nan')
        rec=dict(theta=th,lam=lam,w=w,lg=lg,n=n,T=T,P=P,r=r)
        out.append(rec); print(json.dumps(rec),flush=True)
json.dump(out,open(DATA/'expA.json','w'),indent=1)
