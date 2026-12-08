"""Large filters (m = 2^27..2^30): measured add-till-failure N (data/large/N_*.txt, from code/large/sim_large.cc)
vs the chain (zero-fit), the closed form, and RocksDB's configured number of keys (data/large/rocksdb_num_to_add.txt,
computed by the real ribbon_config.cc @2cf19e04).  -> results/large_m.txt, results/large_m.json, data/large/curves.json
usage: python code/large_m.py [--procs P] [--reuse-curves]   (--reuse-curves keeps the cached chain curves in data/large/curves.json)"""
import sys, os, re, glob, json, math
import numpy as np, warnings
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import DATA, RESULTS
from scipy.stats import binom, beta
from rchain2 import pfail
from runA2 import solve
from closed2 import eps_star as closed_eps, eps_star_lambertw
LM = DATA/'large'
DELTAS = [0.5, 0.1, 0.05]

def rocks_table():
    R = {}
    for line in open(LM/'rocksdb_num_to_add.txt'):
        t = line.split(); k = int(t[0])
        R[(128, k, 0.05)] = int(t[4]); R[(128, k, 0.5)] = int(t[6]); R[(128, k, 0.001)] = int(t[8])
        R[(64, k, 0.05)] = int(t[13]); R[(64, k, 0.5)] = int(t[15])
    return R

def load_N():
    D = {}
    for f in sorted(glob.glob(str(LM/'N_w*_s0_k*.txt'))):
        w, k = map(int, re.findall(r'N_w(\d+)_s0_k(\d+)', f)[0])
        if os.path.getsize(f) == 0: continue   # a run that has not finished its first trial
        a = np.loadtxt(f, ndmin=2)
        if a.size == 0: continue
        D.setdefault((w, k), []).extend(a[:, 1].tolist())
    return {key: np.sort(np.array(v)) for key, v in D.items()}

def cp(x, T):
    lo = beta.ppf(0.025, x, T-x+1) if x > 0 else 0.0; hi = beta.ppf(0.975, x+1, T-x) if x < T else 1.0; return lo, hi

def quantile_ci(N, d):
    T = len(N); i = int(math.floor(d*T))
    lo_i = max(int(binom.ppf(0.025, T, d))-1, 0); hi_i = min(int(binom.ppf(0.975, T, d)), T-1)
    return N[i], N[lo_i], N[hi_i]

def chain_job(a):
    w, k, d = a; m = 2**k
    return (w, k, d, 100*(m/solve(w, m, 0, d)-1))

def pf_job(a):
    w, k, n = a; return (w, k, n, pfail(w, 2**k, n, 0))

if __name__ == '__main__':
    procs = int(sys.argv[sys.argv.index('--procs')+1]) if '--procs' in sys.argv else os.cpu_count()
    R = rocks_table(); D = load_N()
    keys = sorted(D)
    with Pool(procs) as P:
        ch = {(w, k, d): e for w, k, d, e in P.map(chain_job, [(w, k, d) for (w, k) in keys for d in DELTAS])}
        pfc = {(w, k, n): p for w, k, n, p in P.map(pf_job, [(w, k, R[(w, k, d)]) for (w, k) in keys for d in (0.5, 0.05)])}
        # curves for fig3 (k = 14..30); cached in data/large/curves.json (use --reuse-curves to skip recomputing)
        if '--reuse-curves' in sys.argv and (LM/'curves.json').exists():
            cur = [(c['w'], c['log2m'], c['delta'], c['eps_chain']) for c in json.load(open(LM/'curves.json'))]
        else:
            cur = P.map(chain_job, [(w, k, d) for w in (128, 64) for k in range(14, 31) for d in (0.5, 0.05)])
            json.dump([dict(w=w, log2m=k, delta=d, eps_chain=e, eps_closed=closed_eps(2**k, w, d, 0) if k >= 17 else None)
                       for w, k, d, e in cur], open(LM/'curves.json', 'w'), indent=1)
    CUC = {(w, k, d): e for w, k, d, e in cur}
    for key in list(ch):   # reuse curve values where available (identical computation)
        if key in CUC: ch[key] = CUC[key]
    out = []; L = []
    L.append("Large filters: measured eps* (percent) with 95% CI (exact order statistics), vs chain / closed form / RocksDB.")
    L.append("Bit-exact RocksDB standard Ribbon (common.h logic), smash off and first coefficient bit forced (as RocksDB's")
    L.append("Standard128Ribbon filter). ResultRow = uint8 as in the rest of this repo; RocksDB's Standard128 filter uses uint32,")
    L.append("which changes the failure rate by a factor (1-2^-32)/(1-2^-8) and eps* by a relative amount below 1e-5")
    L.append("(measured by direct comparison of the mean N at m = 2^16, 4000 builds: w = 128: 64322.45 vs 64322.27, w = 64: 61979.17 vs 61978.24).")
    L.append("inside = predictor inside the measured CI.  RocksDB eps = m/GetNumToAdd(m) - 1 for kOneIn2 (delta=0.5) / kOneIn20 (delta=0.05).")
    L.append("")
    for (w, k) in keys:
        N = D[(w, k)]; T = len(N); m = 2**k
        for d in DELTAS:
            if T*d < 5: continue
            q, nlo, nhi = quantile_ci(N, d)
            e, elo, ehi = 100*(m/q-1), 100*(m/nhi-1), 100*(m/nlo-1)
            c = ch[(w, k, d)]; cf = closed_eps(m, w, d, 0); lw = eps_star_lambertw(m, w, d)
            rk = R.get((w, k, d)); re_ = 100*(m/rk-1) if rk else None
            ins = lambda v: bool((v is not None) and elo <= v <= ehi)
            row = dict(w=w, log2m=k, T=T, delta=d, eps_meas=e, eps_lo=elo, eps_hi=ehi, eps_chain=c, eps_closed=cf,
                       eps_lambertw=lw, eps_rocksdb=re_, in_chain=ins(c), in_closed=ins(cf), in_rocksdb=ins(re_))
            out.append(row)
            L.append(f"w={w:3d} m=2^{k} T={T:4d} delta={d:<4} measured {e:7.3f} [{elo:7.3f},{ehi:7.3f}]  chain {c:7.3f}{'*' if ins(c) else ' '}"
                     f"  closed {cf:7.3f}{'*' if ins(cf) else ' '}  LambertW {lw:7.3f}"
                     + (f"  RocksDB {re_:7.3f}{'*' if ins(re_) else ' '}" if re_ is not None else ""))
    L.append("(* = inside the measured 95% CI)")
    L.append("")
    L.append("P_fail at RocksDB's configured number of keys (per seed attempt): measured (Clopper-Pearson 95%) vs chain")
    for (w, k) in keys:
        N = D[(w, k)]; T = len(N)
        for d in (0.5, 0.05):
            n = R[(w, k, d)]; x = int((N < n).sum()); lo, hi = cp(x, T); pc = pfc[(w, k, n)]
            out.append(dict(w=w, log2m=k, T=T, target=d, n_rocksdb=n, P_meas=x/T, P_lo=lo, P_hi=hi, P_chain=pc))
            L.append(f"w={w:3d} m=2^{k} target {d:<4} n_RocksDB={n:11d}  measured P_fail={x}/{T}={x/T:.3f} [{lo:.3f},{hi:.3f}]  chain {pc:.4f}"
                     f"{'  (chain inside)' if lo <= pc <= hi else ''}")
    L.append("")
    L.append("Pooled over all measured large sizes (m >= 2^27), per width and target: failures / trials at RocksDB's n,")
    L.append("vs the trial-weighted chain prediction and RocksDB's nominal target. p = binomial P(X <= x) under the nominal target.")
    for w in sorted({w for (w, k) in keys}, reverse=True):
        for d in (0.5, 0.05):
            rr = [r for r in out if r.get('target') == d and r['w'] == w]
            x = sum(round(r['P_meas']*r['T']) for r in rr); T = sum(r['T'] for r in rr)
            if T == 0: continue
            pc = sum(r['P_chain']*r['T'] for r in rr)/T; lo, hi = cp(x, T); p = binom.cdf(x, T, d)
            out.append(dict(pooled=True, w=w, target=d, x=x, T=T, P_meas=x/T, P_lo=lo, P_hi=hi, P_chain=pc, p_vs_target=p))
            L.append(f"w={w:3d} target {d:<4} sizes 2^{min(r['log2m'] for r in rr)}..2^{max(r['log2m'] for r in rr)}: measured {x}/{T} = {x/T:.4f} [{lo:.4f},{hi:.4f}]"
                     f"  chain {pc:.4f}{' (inside)' if lo <= pc <= hi else ''}  target {d}{' (inside)' if lo <= d <= hi else ' (outside)'}  P(X<=x | target) = {p:.2g}")
    L.append("")
    L.append("Space: RocksDB's kOneIn20 allocation vs what is needed for a 1-in-20 failure chance per attempt (chain, and measured 5% quantile).")
    L.append("bits/key = (1+eps)*r for r result bits per slot; r = 7 (about 1% FP) used for the byte figures in this block (the Impact block below uses r = 8).")
    for (w, k) in keys:
        m = 2**k; n = R[(w, k, 0.05)]; er = 100*(m/n-1); ec = ch[(w, k, 0.05)]
        mrow = [r for r in out if r.get('delta') == 0.05 and r['w'] == w and r['log2m'] == k]
        mm = f"measured 5% quantile {mrow[0]['eps_meas']:.3f} [{mrow[0]['eps_lo']:.3f},{mrow[0]['eps_hi']:.3f}]" if mrow else "measured 5% quantile: too few trials"
        dpp = er - ec; dbits = dpp/100*7; mb = dbits*1e9/8/1e6
        out.append(dict(w=w, log2m=k, eps_rocksdb_1in20=er, eps_chain_1in20=ec, excess_pp=dpp, excess_bits_per_key_r7=dbits, MB_per_1e9_keys_r7=mb))
        L.append(f"w={w:3d} m=2^{k}: RocksDB {er:.3f}%  chain-needed {ec:.3f}%  excess {dpp:+.3f} pp = {dbits:+.4f} bits/key = {mb:+.2f} MB per 1e9 keys (r=7);  {mm}")
    L.append("")
    L.append("Context, earlier runs m = 2^20..2^26 (data/targets.json): measured eps* (95% CI) vs chain curve and RocksDB's rule.")
    T0 = json.load(open(DATA/'targets.json'))['eps']
    CU = {(c['w'], c['log2m'], c['delta']): c for c in json.load(open(LM/'curves.json'))}
    for r in sorted([r for r in T0 if r['w'] in (64, 128) and r['smash'] == 0 and r['delta'] in (0.5, 0.05) and 20 <= r['log2m'] <= 26],
                    key=lambda r: (r['w'], r['log2m'], -r['delta'])):
        w, k, d = r['w'], r['log2m'], r['delta']; e, elo, ehi = 100*r['eps_star'], 100*r['eps_lo'], 100*r['eps_hi']
        c = CU[(w, k, d)]['eps_chain']; rk = R.get((w, k, d)); re_ = 100*(2**k/rk-1) if rk else None
        ins = lambda v: v is not None and elo <= v <= ehi
        L.append(f"w={w:3d} m=2^{k} T={r['T']:4d} delta={d:<4} measured {e:7.3f} [{elo:7.3f},{ehi:7.3f}]  chain {c:7.3f}{'*' if ins(c) else ' '}"
                 + (f"  RocksDB {re_:7.3f}{'*' if ins(re_) else ' '}" if re_ is not None else ""))
        out.append(dict(context=True, w=w, log2m=k, T=r['T'], delta=d, eps_meas=e, eps_lo=elo, eps_hi=ehi, eps_chain=c, eps_rocksdb=re_))
    L.append("")
    L.append("Impact at each new large size, both targets: RocksDB's overhead minus the measured eps* (pp; + = RocksDB over-allocates),")
    L.append("with the measured CI mapped the same way, and the chain's gap to RocksDB. bits/key = r*eps with r = 8 result bits")
    L.append("(FP rate 2^-8); MB per 1e9 keys = bits/key * 1e9 / 8 / 1e6.")
    for r in [r for r in out if 'eps_meas' in r and not r.get('context') and r['delta'] in (0.5, 0.05) and r['eps_rocksdb'] is not None]:
        g = r['eps_rocksdb'] - r['eps_meas']; glo = r['eps_rocksdb'] - r['eps_hi']; ghi = r['eps_rocksdb'] - r['eps_lo']
        gc = r['eps_rocksdb'] - r['eps_chain']; mb = g/100*8*1e9/8/1e6
        sig = "RocksDB inside measured CI" if glo <= 0 <= ghi else ("RocksDB over-allocates" if glo > 0 else "RocksDB under-allocates")
        out.append(dict(impact=True, w=r['w'], log2m=r['log2m'], delta=r['delta'], rocks_minus_meas=g, lo=glo, hi=ghi, rocks_minus_chain=gc, MB_per_1e9_r8=mb))
        L.append(f"w={r['w']:3d} m=2^{r['log2m']} delta={r['delta']:<4} RocksDB - measured = {g:+.3f} pp [{glo:+.3f},{ghi:+.3f}]  RocksDB - chain = {gc:+.3f} pp"
                 f"  ({mb:+.2f} MB per 1e9 keys at r=8, point estimate)  -> {sig}")
    open(RESULTS/'large_m.txt', 'w').write('\n'.join(L)+'\n'); json.dump(out, open(RESULTS/"large_m.json", "w"), indent=1, default=float)
    print('\n'.join(L))
