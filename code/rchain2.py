# Numerically exact queue chain for RocksDB standard Ribbon (forced c0=1), fixed n (multinomial) via a contour integral.
# Verified against bit-exact simulation (see README); the Markov property itself is not proved.
import numpy as np, math, cmath
def colmat(w, lam, r=8, forced=True):
    W=w+1; lam=complex(lam)
    kmax=int(abs(lam)+12*math.sqrt(abs(lam)+1)+20)
    q=np.arange(W,dtype=float)
    pin=np.minimum(2.0**(q-w),1.0)
    pin1=(2.0**q-1)*2.0**(-w) if forced else pin
    def Smat(pv):
        S=np.zeros((W,W))
        for i in range(W):
            if i<w: S[i,i+1]=1-pv[i]
            S[i,i]+=pv[i]*2.0**(-r)
        return S
    S=Smat(pin); S1=Smat(pin1)
    # sum_{k>=1} p_k S1 S^{k-1}
    p=[cmath.exp(-lam)]
    for k in range(1,kmax): p.append(p[-1]*lam/k)
    acc=np.zeros((W,W),complex); Sk=np.eye(W)
    for k in range(1,kmax): acc+=p[k]*Sk; Sk=Sk@S
    A1=S1@acc
    Dn=np.zeros((W,W)); Dn[0,0]=1
    for i in range(1,W): Dn[i,i-1]=1-2.0**(-i); Dn[i,i]=2.0**(-i)
    Down=np.zeros((W,W)); Down[0,0]=1
    for i in range(1,W): Down[i,i-1]=1
    if forced: return p[0]*Dn + A1@Down
    return (p[0]*np.eye(W) + A1)@Dn
def matpow_vec(v,M,e):
    while e:
        if e&1: v=v@M
        e>>=1
        if e: M=M@M
    return v
def surv_pois(w,m,lam_total,smash,r=8):
    """E[survive] for independent Poisson column counts with total mean lam_total (complex ok)"""
    nb=m-w+1
    if smash: tot=nb+w//2; pe=(w//4+1)/tot; pb=1/tot
    else: pe=pb=1/nb
    v=np.zeros(w+1,complex); v[0]=1
    if nb==1: return (v@colmat(w,lam_total,r)).sum()
    v=v@colmat(w,lam_total*pe,r)
    if nb>2: v=matpow_vec(v,colmat(w,lam_total*pb,r),nb-2)
    v=v@colmat(w,lam_total*pe,r)
    return v.sum()
def pfail(w,m,n,smash,r=8,K=None,span=None):
    """Fixed-n (multinomial) failure probability: [z^n] F(z) / [z^n] e^{n(z-1)} on the contour z=e^{i phi}, |phi|<h.
    The original truncated at h = 7/sqrt(n) with K~33 points, which is ~9% off at m=2^10 (w=64) but negligible
    for m >= 2^14.  Fixed: span defaults to 7 for n >= 16384 and to 24 below, and K scales with w*h."""
    n=float(n)
    if span is None: span=7.0 if n>=16384 else 24.0
    h=min(span/math.sqrt(n),math.pi)
    if K is None: K=max(21,int(6*w*h)+1)
    phis=np.linspace(-h,h,K); wts=np.ones(K); wts[0]=wts[-1]=0.5
    num=0; den=0
    for ph,wt in zip(phis,wts):
        z=cmath.exp(1j*ph)
        base=cmath.exp(n*(z-1)-1j*n*ph)
        num+=wt*base*surv_pois(w,m,n*z,smash,r); den+=wt*base
    return 1-(num/den).real
def nstar(w,m,smash,delta,r=8,iters=34):
    lo,hi=1.0,float(m)
    for _ in range(iters):
        mid=(lo+hi)/2
        if pfail(w,m,mid,smash,r)<delta: lo=mid
        else: hi=mid
    return lo
