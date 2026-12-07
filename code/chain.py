import numpy as np, math
from theta import theta
def trans(w, lam, forced=False, kmax=60, r=None):
    """One-column transition matrix on Q in [0,w] (row-vector convention).
    forced=True: c0=1 forced (RocksDB). The FIRST arrival in a column then uses the kill law (2^Q-1)2^-w
    (fix: the original omitted it, which is harmless below ln 2 but wrong above). r = result bits: a dependent row
    is harmless w.p. 2^-r (None = every dependency is fatal)."""
    W=w+1; q=np.arange(W)
    keep=0.0 if r is None else 2.0**(-r)
    def Smat(pv):
        S=np.zeros((W,W))
        for i in range(W):
            if i<w: S[i,i+1]=1-pv[i]
            S[i,i]+=pv[i]*keep
        return S
    pin=np.minimum(2.0**(q-w),1.0)
    pin1=(2.0**q-1)*2.0**(-w)
    S=Smat(pin); S1=Smat(pin1)
    Dn=np.zeros((W,W)); Dn[0,0]=1
    for i in range(1,W): Dn[i,i-1]=1-2.0**(-i); Dn[i,i]=2.0**(-i)
    Down=np.zeros((W,W)); Down[0,0]=1
    for i in range(1,W): Down[i,i-1]=1
    p=[math.exp(-lam)]; 
    for k in range(1,kmax): p.append(p[-1]*lam/k)
    Sk=np.eye(W); A0=p[0]*np.eye(W); acc=np.zeros((W,W))
    for k in range(1,kmax): acc+=p[k]*Sk; Sk=Sk@S      # sum_{k>=1} p_k S^(k-1)
    if not forced: return (A0+S@acc)@Dn
    return A0@Dn + (S1@acc)@Down
def rate(w,lam,forced=False):
    M=trans(w,lam,forced); W=w+1
    t=np.linalg.solve(np.eye(W)-M, np.ones(W))
    return 1/t[0]
def pfail(w,m,n,forced=False):
    """Poisson-column (not fixed-n) first-failure probability; see rchain2.py for fixed n."""
    nb=m-w+1; lam=n/nb; M=trans(w,lam,forced)
    v=np.zeros(w+1); v[0]=1; P=M.copy(); e=nb
    while e:
        if e&1: v=v@P
        P=P@P; e>>=1
    return 1-v.sum()
