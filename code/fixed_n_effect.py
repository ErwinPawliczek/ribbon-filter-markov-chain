"""Fixed number of keys n versus independent Poisson column counts, same chain, same mean.
Prints Lambda_fixed/Lambda_Poisson with Lambda = -ln(1-P_fail).  -> results/fixed_n_effect.txt"""
import sys, os, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rchain2 import pfail, surv_pois
print("w   m      n      P_fixed   P_poisson  Lambda ratio")
for (w, m, n) in ((128, 2**16, 63300), (128, 2**16, 64383), (64, 2**16, 60300)):
    pf = pfail(w, m, n, False); pp = 1 - surv_pois(w, m, n, False).real
    print(f"{w:3d} 2^16 {n:6d}  {pf:.5f}   {pp:.5f}    {math.log(1-pf)/math.log(1-pp):.3f}")
