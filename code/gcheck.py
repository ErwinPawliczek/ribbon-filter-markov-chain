import numpy as np, math, sys, json
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); from chain import trans; from rchain2 import colmat
from paths import DATA
def lamt(t): return t/math.expm1(t)
def G(M,th,w):
    t=np.linalg.solve(np.eye(w+1)-M,np.ones(w+1)); return (1/t[0])*math.exp(th*w)*2/th**2
D={round(d['theta_lundberg'],2):d['G_forced'] for d in json.load(open(DATA/'decay_fit.json'))}
print("theta  G_uniform(chain.py)  G_forced(chain.py)  G_forced(rchain2.colmat)  e^-theta*G_uniform  closed-form fit  queue-model measurement (data/decay_fit.json)")
rows=[]
for th in (0.02,0.05,0.1,0.2,0.3,0.4):
    lam=lamt(th); w=int(round(16/th))
    gu=G(trans(w,lam,False,kmax=60),th,w); gfo=G(trans(w,lam,True,kmax=60),th,w); gfr=G(colmat(w,lam,r=60,forced=True).real,th,w)
    fit=math.exp(3.232*th-2.4*th*th+2*th**3)/(2-math.exp(th))
    rows.append((th,gfr))
    print(f"{th:5.3f}  {gu:8.4f}  {gfo:8.4f}  {gfr:8.4f}  {math.exp(-th)*gu:8.4f}  {fit:8.4f}  {D.get(round(th,2),float('nan')):8.3f}")

import numpy as np
x=[t for t,_ in rows[:3]]; y=[g for _,g in rows[:3]]
print("G_forced(0) by quadratic extrapolation through theta=0.02,0.05,0.1: %.4f"%np.polyval(np.polyfit(x,y,2),0))
