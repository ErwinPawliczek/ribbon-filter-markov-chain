import math,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from theta import theta as theta_of
from paths import load_table_a
def G_forced(th): return math.exp(3.232*th-2.4*th*th+2*th**3)/(2-math.exp(th))
def base(n,m,w,smash):
    nb=m-w+1; lam=n/nb; th=theta_of(lam)
    B=2*w/th-4/th**2
    bulk_rate=th*th/2*G_forced(th)
    if smash:
        x=(w//4+1)
        B-= (math.exp(th*x)-1)*2/th**2-2*x*lam/th
        L=max(nb-B,0)*bulk_rate*math.exp(-th*w) + 2*th*math.exp(-th*(w-x))
    else:
        L=max(nb-B,0)*bulk_rate*math.exp(-th*w)
    return L
def Lam(n,m,w,smash,r=8):
    L=base(n,m,w,smash); h=1e-4
    a=(math.log(base(n*(1+h),m,w,smash))-math.log(L))/math.log(1+h)
    return L*(1-2.0**-r)*math.exp(-a*a/(2*n))
def eps_star(m,w,delta,smash):
    t=-math.log(1-delta); lo,hi=m*0.5,m*0.99999
    for _ in range(60):
        mid=(lo+hi)/2
        if Lam(mid,m,w,smash)<t: lo=mid
        else: hi=mid
    return 100*(m/lo-1)
def eps_star_lambertw(m,w,delta,r=8):
    """Bulk-only closed form (no start-up deficit, smash or fixed-n terms):
    u = -2 W_{-1}(-w sqrt(L/(2 nb G (1-2^-r)))), theta = u/w, eps* = m/(lam nb) - 1, with G iterated (3x)."""
    from scipy.special import lambertw
    nb=m-w+1; L=-math.log(1-delta); q=1-2.0**-r; th=2.0/w*3
    for _ in range(4):
        G=G_forced(th)
        x=-w*math.sqrt(L/(2*nb*G*q))
        u=-2*lambertw(x,-1).real; th=u/w
    lam=th/math.expm1(th)
    return 100*(m/(lam*nb)-1)

if __name__=='__main__':
    rows=load_table_a()
    print("closed form (no chain), Lambert-W-free numerical inversion of Lam; strict = inside [lo,hi], widened = +-0.005pp")
    for kmin in (20,18,17,14):
        sel=[r for r in rows if r[2]>=kmin and r[0]>=64]; st=wd=0; mx=0
        for (w,sm,k,T,d,e,lo,hi) in sel:
            ec=eps_star(2**k,w,d,sm); st+=lo<=ec<=hi; wd+=lo-0.005<=ec<=hi+0.005; mx=max(mx,abs(ec-e))
        print(f"  m>=2^{kmin}, w in {{64,128}}: cells={len(sel)} strict={st} widened={wd} max|dev|={mx:.3f}pp")
    print("pure Lambert-W form (bulk only, no start-up/smash/fixed-n terms), smash=0 cells:")
    for kmin in (24,22,20,18):
        sel=[r for r in rows if r[2]>=kmin and r[0]>=64 and r[1]==0]; st=0; mx=0; devs=[]
        for (w,sm,k,T,d,e,lo,hi) in sel:
            ec=eps_star_lambertw(2**k,w,d); st+=lo<=ec<=hi; devs.append(ec-e)
        import statistics
        print(f"  m>=2^{kmin}: cells={len(sel)} inside CI={st} max|dev|={max(map(abs,devs)):.3f}pp mean dev={statistics.mean(devs):+.3f}pp")
