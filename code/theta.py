import math
def theta(lam):
    # root of lam*(e^t-1)=t, t>0
    lo,hi=1e-12,10.0
    for _ in range(200):
        t=(lo+hi)/2
        if lam*(math.expm1(t))-t>0: hi=t
        else: lo=t
    return t
