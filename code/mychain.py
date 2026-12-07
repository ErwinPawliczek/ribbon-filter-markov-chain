# Independent implementation (written from the description in DERIVATION.md, not from Erwin's code) of the
# 1-D chain on Q in [0,w], forced c0=1, r result bits, with exact fixed-n de-Poissonisation by full-circle FFT.
# Column step at intensity mu (Poisson arrivals): arrivals one at a time; arrival j (j=1 first) is dependent with
# prob q1(Q)=(2^Q-1)2^-w (j=1) or q(Q)=2^(Q-w) (j>1); dependent -> harmless w.p. 2^-r (Q unchanged) else mass lost;
# independent -> Q+1. After arrivals: if >=1 arrival the column is pivoted (Q-1); if none, pivoted w.p. 1-2^-Q.
import numpy as np, math
def column(V, mus, w, r, ereal=None):
    # V: (K, w+1) complex state for K contour points; mus: (K,) complex intensities
    Qs=np.arange(w+1); q=np.minimum(2.0**(Qs-w),1.0); q1=(2.0**Qs-1)*2.0**(-w); keep=2.0**(-r)
    def arrive(U,qq):
        out=U*(qq*keep)[None,:]
        out[:,1:]+=U[:,:-1]*(1-qq[:-1])[None,:]
        return out  # at Q=w an independent arrival is impossible (qq=1 there for later arrivals; q1(w)<1 handled: mass beyond w dropped -> impossible state)
    amax=np.abs(mus).max(); kmax=int(amax+10*math.sqrt(amax+1)+15)
    e=(np.exp(-mus) if ereal is None else np.full(mus.shape,math.exp(-ereal),complex))[:,None]
    none=V*e
    # empty column with no arrivals
    res=none*(2.0**(-Qs))[None,:]; res[:,:-1]+=none[:,1:]*(1-2.0**(-Qs[1:]))[None,:]
    U=arrive(V,q1); coef=e*mus[:,None]; acc=coef*U
    for k in range(2,kmax):
        U=arrive(U,q); coef=coef*mus[:,None]/k; acc+=coef*U
    down=np.zeros_like(acc); down[:,:-1]=acc[:,1:]; down[:,0]+=acc[:,0]  # Q=0 with arrivals cannot happen after an independent arrival; keep for safety
    return res+down
def pfail_curve(w,m,n0,smash=False,r=8):
    nb=m-w+1; K=1<<max(8,math.ceil(math.log2(30*math.sqrt(n0)+64)))
    z=np.exp(2j*np.pi*np.arange(K)/K)
    if smash: tot=nb+2*(w//4); probs=[(w//4+1)/tot]+[1/tot]*(nb-2)+[(w//4+1)/tot]
    else: probs=[1/nb]*nb
    V=np.zeros((K,w+1),complex); V[:,0]=1
    # group identical interior columns via repeated squaring is not linear-in-V per point... do direct loop
    for p in probs: V=column(V,n0*p*z,w,r,ereal=n0*p)   # exp(-mu) real: equals e^{-mu z} * e^{mu(z-1)} => F directly
    F=V.sum(1)     # E_{Pois(n0)}[surv z^N]
    c=np.fft.fft(F).real/K           # coefficients c_N = P(surv, N)
    def P(n):
        pn=math.exp(n*math.log(n0)-n0-math.lgamma(n+1)); return 1-c[n%K]/pn
    return P
def pfail_pois(w,m,mu,r=8):
    nb=m-w+1; V=np.zeros((1,w+1),complex); V[:,0]=1
    for _ in range(nb): V=column(V,np.array([mu/nb+0j]),w,r)
    return 1-V.sum().real
def colmats(w,mus,r,ereal):
    # batched column operator matrices M[k] (w+1)x(w+1): row-vector convention v' = v @ M
    K=len(mus); W=w+1; M=np.zeros((K,W,W),complex)
    for i in range(W):
        V=np.zeros((K,W),complex); V[:,i]=1; M[:,i,:]=column(V,mus,w,r,ereal)
    return M
def bpow_apply(v,M,e):
    # v: (K,W), M: (K,W,W)
    while e:
        if e&1: v=np.einsum('kw,kwx->kx',v,M)
        e>>=1
        if e: M=M@M
    return v
def pfail_curve_fast(w,m,n0,smash=False,r=8,K=None):
    nb=m-w+1
    if K is None: K=1<<max(7,math.ceil(math.log2(16*math.sqrt(n0)+64)))
    z=np.exp(2j*np.pi*np.arange(K)/K)
    V=np.zeros((K,w+1),complex); V[:,0]=1
    if smash:
        tot=nb+2*(w//4); pe=(w//4+1)/tot; pb=1/tot
    else: pe=pb=1/nb
    V=column(V,n0*pe*z,w,r,ereal=n0*pe)
    V=bpow_apply(V,colmats(w,n0*pb*z,r,n0*pb),nb-2)
    V=column(V,n0*pe*z,w,r,ereal=n0*pe)
    c=np.fft.fft(V.sum(1)).real/K
    def P(n):
        pn=math.exp(n*math.log(n0)-n0-math.lgamma(n+1)); return 1-c[n%K]/pn
    return P
