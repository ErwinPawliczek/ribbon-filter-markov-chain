import math,sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from chain import trans
from multiprocessing import Pool
def lamt(t): return t/math.expm1(t)
def Pfun(z,lam,J=200):
    phi=lambda x: math.exp(lam*(x-1)); p=1.0
    for j in range(J):
        x=z/2**j
        p*= phi(0.5)/(1-lam) if abs(x-1)<1e-12 else (1-x)*phi(x/2)/(phi(x)-x)
    return p
def a_of(th):
    lam=lamt(th); z0=math.exp(th); P0=1/Pfun(1.0,lam)
    A=(z0-1)*math.exp(lam*(z0/2-1))*P0*Pfun(z0/2,lam)/(z0*(lam*z0-1))
    return A/th
def G_of(args):
    th,forced=args; lam=lamt(th)
    w=int(round(16/th)); M=trans(w,lam,forced)
    t=np.linalg.solve(np.eye(w+1)-M,np.ones(w+1)); r=1/t[0]
    return r*math.exp(th*w)*2/th**2
if __name__=='__main__':
    ths=[0.02,0.03,0.05,0.075,0.1,0.15,0.2,0.25,0.3,0.35,0.4,0.45]   # theta<0.02 needs w>800: very slow
    with Pool(os.cpu_count()) as p:
        Gu=p.map(G_of,[(t,False) for t in ths]); Gf=p.map(G_of,[(t,True) for t in ths])
    print("theta    a(theta)  G_unif   G_forced  k_u=G/a  (G_u-1)/th (G_f-1)/th  2k_u(1-e^th/2)")
    for t,gu,gf in zip(ths,Gu,Gf):
        a=a_of(t); k=gu/a
        print(f"{t:6.3f}  {a:8.5f}  {gu:8.5f} {gf:8.5f}  {k:8.5f}  {(gu-1)/t:8.4f}  {(gf-1)/t:8.4f}  {2*k*(1-math.exp(t)/2):8.5f}")
