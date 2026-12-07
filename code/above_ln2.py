"""Above ln 2 the failure-cluster rate is r = 2^-w * E[kill mass].  Closed forms via the stationary queue P(z):
  uniform coefficients:  P(z) = P(0) prod_j F(z/2^j), F(x) = (1-x) phi(x/2) / (phi(x) - x);   r = 2^-w (e^lam - 1) P(2)
  forced c0=1 (RocksDB): P(z) = P(0) prod_j F(z/2^j), F(x) = e^-lam (1-x) / (phi(x) - x);     r = 2^-w [(e^lam - 1) P(2) - (1 - e^-lam)]
with phi(x) = exp(lam (x-1)), P normalised by P(1)=1.  Compared with 1/(expected time to first kill) of the exact chain
(chain.trans, every dependency fatal)."""
import numpy as np, math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chain import trans
def lamt(t): return t/math.expm1(t)
def P(z, lam, forced, J=300):
    phi = lambda x: math.exp(lam*(x-1)); p = 1.0
    for j in range(J):
        x = z/2**j
        if abs(x-1) < 1e-12: p *= (math.exp(-lam) if forced else phi(0.5))/(1-lam)
        else: p *= (math.exp(-lam) if forced else phi(x/2))*(1-x)/(phi(x)-x)
    return p
def chain_rate(w, lam, forced):
    M = trans(w, lam, forced, kmax=80); t = np.linalg.solve(np.eye(w+1)-M, np.ones(w+1)); return 1/t[0]
print("theta  w | uniform: chain/formula | forced: chain/(forced formula)   chain/(uniform formula applied to forced)")
for th in (0.9, 1.0, 1.2, 1.5):
    lam = lamt(th); P2u = P(2, lam, False)/P(1, lam, False); P2f = P(2, lam, True)/P(1, lam, True)
    for w in (16, 20, 24):
        fu = 2.0**-w*(math.exp(lam)-1)*P2u
        ff = 2.0**-w*((math.exp(lam)-1)*P2f-(1-math.exp(-lam)))
        print(f"{th:4.1f} {w:3d} |  {chain_rate(w, lam, False)/fu:9.6f}  |  {chain_rate(w, lam, True)/ff:9.6f}   {chain_rate(w, lam, True)/fu:7.4f}")
