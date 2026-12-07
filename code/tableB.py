import re,math,sys,pickle,os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from multiprocessing import Pool
from rchain2 import pfail
import csv, json
from paths import DATA, RESULTS
NAME={0.5:'kOneIn2',0.05:'kOneIn20',0.001:'kOneIn1000'}
rows=[]
for r in csv.DictReader(open(DATA/'targets_pfail_at_rocksdb_n.csv')):
    rows.append((int(r['w']),int(r['smash']),int(r['log2m']),float(r['delta_nominal']),r['src'],float(r['eps_rocks']),
                 float(r['P_fail']),float(r['P_lo']),float(r['P_hi'])))
# RocksDB's n: tables (m <= 2^17, data/rocksdb_tables.json, copied from util/ribbon_config.cc) or GetFactorForLarge
TAB=json.load(open(DATA/'rocksdb_tables.json'))
fpp={128:0.0038,64:0.0083}
def rocks_n(w,s,k,d):
    t=TAB[f"{NAME[d]}_{w}_{'smash' if s else 'nosmash'}"]; m=2**k
    if k<17: return int(t[str(k)])
    final=(1<<17)/t['17']; base=final-17*fpp[w]
    return int(m/(base+k*fpp[w]))
def job(r):
    w,s,k,d,src_,er,P,lo,hi=r
    n=rocks_n(w,s,k,d)
    return r+(n,pfail(w,2**k,n,s))
if __name__=='__main__':
    sel=[r for r in rows if r[2]>=14 and r[3] in NAME]
    with Pool(int(os.environ.get('PROCS','8'))) as p: out=p.map(job,sel)
    pickle.dump(out,open(RESULTS/'chainB.pkl','wb'))
    nin=0
    for o in out:
        w,s,k,d,src_,er,P,lo,hi,n,pc=o
        flag='' if lo<=pc<=hi else ' <-- outside'; nin+= (lo<=pc<=hi)
        print(f"w={w:3d} s={s} m=2^{k} d={d:<6} n_rocks={n:>9d} measured={P:.4f} [{lo:.4f},{hi:.4f}] chain={pc:.4f}{flag}")
    print(f'Table B: chain inside measured 95% CI: {nin}/{len(out)}')
