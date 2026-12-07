import re,glob,math
from scipy.stats import chi2
for f in sorted(glob.glob(str(__import__('pathlib').Path(__file__).resolve().parent.parent/'data'/'lawtest'/'lt_*.txt'))):
    L=open(f).read().splitlines(); hdr=L[0]
    K=[l for l in L if l.startswith('K ')]; E=[l for l in L if l.startswith('E ')]
    def chi(lines,minexp=5,filt=lambda l:True,pick=None):
        c=0;dof=0;zs=[]
        for l in lines:
            if not filt(l): continue
            nums=re.findall(r'[-+]?\d+\.?\d*(?:e[-+]?\d+)?',l.split('  ',1)[1] if False else l)
            z=float(l.split('z=')[1])
            # expected count
            body=re.sub(r'Q=\s*','Q=',l).split()
            if l.startswith('K'): a=float(body[3]); p=float(body[6])
            else: a=float(body[5]); p=float(body[8])
            if a*p<minexp or a*(1-p)<minexp: continue
            c+=z*z; dof+=1; zs.append(z)
        return c,dof,(1-chi2.cdf(c,dof)) if dof else float('nan'),max(map(abs,zs)) if zs else 0
    print(__import__("os").path.basename(f), hdr)
    for fl in (1,0):
        c,d,p,mz=chi(K,filt=lambda l:f' f={fl} ' in l); print(f"  kill law first={fl}: chi2={c:.1f} dof={d} p={p:.3f} max|z|={mz:.2f}")
    for s in (0,1):
        c,d,p,mz=chi(E,filt=lambda l:f'E s={s} N0=1' in l); print(f"  empty law (N0=1) set={'pre-first-dep' if s==0 else 'fully-surviving runs'}: chi2={c:.1f} dof={d} p={p:.3g} max|z|={mz:.2f}")
    c,d,p,mz=chi(E,filt=lambda l:'E s=0 N0=0' in l,minexp=0)
    bad=[l for l in E if 'E s=0 N0=0' in l and float(re.sub(r'Q=\s*','Q=',l).split()[6])>0]
    print(f"  empty with >=1 arrival (should be 0): violations={len(bad)}")
