import numpy as np, math, pickle, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import RESULTS, load_table_a
from multiprocessing import Pool
def curve(w,m,smash,n0,r=8):
    nb=m-w+1; sd=math.sqrt(n0)
    K=1<<max(7,math.ceil(math.log2(24*sd+64)))
    phi=2*np.pi*np.arange(K)/K; z=np.exp(1j*phi)
    if smash: tot=nb+w//2; pe=(w//4+1)/tot; pb=1/tot
    else: pe=pb=1/nb
    W=w+1; q=np.arange(W,dtype=float)
    pin=np.minimum(2.0**(q-w),1.0); pin1=(2.0**q-1)*2.0**(-w); red=2.0**(-r); hole=2.0**(-q)
    def applyS(u,pv):
        out=u*(pv*red); out[:,1:]+=u[:,:-1]*(1-pv[:-1]); return out
    def Dn(u):
        out=u*hole; out[:,:-1]+=u[:,1:]*(1-hole[1:]); return out
    def Down(u):
        out=np.zeros_like(u); out[:,:-1]=u[:,1:]; out[:,0]+=u[:,0]; return out
    def column(v,lam):
        mu=lam*z; kmax=int(lam+9*math.sqrt(lam+1)+10)
        p0=math.exp(-lam); acc=np.zeros_like(v); u=applyS(v,pin1); pk=np.full(K,p0,complex)
        for k in range(1,kmax):
            pk=pk*mu/k; acc+=pk[:,None]*u; u=applyS(u,pin)
        return p0*Dn(v)+Down(acc)
    v=np.zeros((K,W),complex); v[:,0]=1
    cols=[pe]+[pb]*(nb-2)+[pe] if nb>=2 else [1.0]
    for pc in cols: v=column(v,n0*pc)
    F=v.sum(axis=1)
    c=np.fft.fft(F).real/K      # c[k] = P(surv, N=k) (k mod K)
    ks=np.arange(max(1,int(n0-8*sd)),int(n0+8*sd)+1)
    pm=np.exp(ks*math.log(n0)-n0-np.array([math.lgamma(k+1) for k in ks]))
    out={}
    for k,pk_ in zip(ks,pm):
        if pk_>1e-12: out[int(k)]=1-c[k%K]/pk_
    return out
def job(args):
    w,s,k,n0=args
    return (w,s,k,curve(w,2**k,s,n0))
if __name__=='__main__':
    rows=load_table_a()
    cfg={}
    for (w,s,k,T,d,e,lo,hi) in rows:
        if k<14 and d==0.05: cfg[(w,s,k)]=2**k/(1+e/100)
    for (w,s,k,T,d,e,lo,hi) in rows:
        if k<14 and (w,s,k) not in cfg and d==0.5: cfg[(w,s,k)]=2**k/(1+e/100)
    jobs=[(w,s,k,n0) for (w,s,k),n0 in cfg.items()]
    jobs.sort(key=lambda j:-j[2])
    with Pool(int(os.environ.get('PROCS','8'))) as p: res=p.map(job,jobs,chunksize=1)
    pickle.dump(res,open(RESULTS/'smallcurves.pkl','wb'))
