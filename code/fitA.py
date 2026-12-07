# Fit measured decay rate kappa: ln r(w) = a - kappa*w at fixed lambda (queue model, any death fatal). NUMERICAL.
import json,numpy as np,math,sys,os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import DATA
L=[json.loads(l) for l in open(DATA/'expA.log') if l.startswith('{')]
out=[]
for th in sorted(set(d['theta'] for d in L)):
    D=[d for d in L if d['theta']==th and 0.02<d['P']<0.98]
    if len(D)<3: continue
    w=np.array([d['w'] for d in D],float); P=np.array([d['P'] for d in D]); T=np.array([d['T'] for d in D])
    m=np.array([2.0**d['lg'] for d in D]); r=-np.log(P)/(m-w+1)
    se=np.sqrt((1-P)/(T*P))/np.abs(np.log(P)); W=1/se**2
    A=np.vstack([np.ones_like(w),-w]).T; Wm=np.diag(W)
    cov=np.linalg.inv(A.T@Wm@A); b=cov@A.T@Wm@np.log(r)
    lam=D[0]['lam']; eps=1-lam
    G=np.exp(b[0])/(th*th/2)   # prefactor relative to theta^2/2 (if kappa=theta)
    # prefactor with slope forced to min(theta,ln2)
    kap=min(th,math.log(2)); a_forced=np.average(np.log(r)+kap*w,weights=W)
    rec=dict(theta_lundberg=th,lam=lam,eps_ribbon=eps,two_eps=2*eps,kappa_fit=b[1],kappa_se=math.sqrt(cov[1,1]),
             w_range=[int(w.min()),int(w.max())],npts=len(D),A_forced=math.exp(a_forced),G_forced=math.exp(a_forced)/(th*th/2))
    out.append(rec)
    print("theta=%.2f lam=%.4f 2eps=%.3f ln2cap=%.3f  kappa=%.3f +- %.3f  w=%s n=%d  A(forced)=%.4g G=A/(th^2/2)=%.3f"%(th,lam,2*eps,min(th,math.log(2)),b[1],math.sqrt(cov[1,1]),rec['w_range'],len(D),rec['A_forced'],rec['G_forced']))
json.dump(out,open(DATA/'decay_fit.json','w'),indent=1)
