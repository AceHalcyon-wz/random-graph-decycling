"""r1655_m3ext_fit.py : fit the extended third-moment scan (r1652_m3ext.py).
usage: r1655_m3ext_fit.py outjson
For each (d,n): closed-form check of E1,E2 (R1637), range across graphs, OLS
E[e(S)^3] = A + B*T3 (resid, R2), and cross-sectional regressions of
log X_pf, X_pf, log X_raw on T3.
"""
import glob, json, math, sys, os
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')

def ols(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    X = np.column_stack([np.ones(len(y)), x])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    ss = float(np.sum((y - y.mean())**2))
    r2 = 1 - float(np.sum(resid**2))/ss if ss > 0 else 1.0
    return beta, float(np.max(np.abs(resid))), r2

def closed(d, n, k):
    """E|E(S)| and Var for uniform k-subset, d-regular (R1637)."""
    def fall(x, j):
        v = 1.0
        for i in range(j): v *= (x - i)
        return v
    m = d*n/2.0
    E1 = m*fall(k,2)/fall(n,2)
    # E[X^2] = E1 + 2[ n*C(d,2)*(k)_3/(n)_3 + (C(m,2)-n*C(d,2))*(k)_4/(n)_4 ]
    c2 = n*d*(d-1)/2.0
    E2 = E1 + 2*( c2*fall(k,3)/fall(n,3) + (m*(m-1)/2.0 - c2)*fall(k,4)/fall(n,4) )
    return E1, E2

def main():
    out = {}
    files = sorted(glob.glob('logs/r1652_d*_n*.json'))
    print('files', len(files))
    for p in files:
        D = json.load(open(p))
        d = D['d']; n = D['n']; k = D['k']; rows = D['rows']
        T3 = np.array([r['T3'] for r in rows], float)
        E1 = np.array([r['E1'] for r in rows], float)
        E2 = np.array([r['E2'] for r in rows], float)
        E3 = np.array([r['E3'] for r in rows], float)
        Xr = np.array([r['Xr'] for r in rows], float)
        Xp = np.array([r['Xp'] for r in rows], float)
        cE1, cE2 = closed(d, n, k)
        bE3, mres, r2E3 = ols(T3, E3)
        Xp_pos = np.maximum(Xp, 0.5); Xr_pos = np.maximum(Xr, 0.5)
        blp, _, r2lp = ols(T3, np.log(Xp_pos))
        bp, _, r2p = ols(T3, Xp)
        blr, _, r2lr = ols(T3, np.log(Xr_pos))
        bpf, _, r2pf = ols(T3, Xp_pos)
        bE1, m1, _ = ols(T3, E1); bE2, m2, _ = ols(T3, E2)
        eps = 1e-12
        rec = dict(d=d, n=n, k=k, G=D['G'], secs=D['secs'],
                   E1=float(E1.mean()), E1_range=float(E1.max()-E1.min()),
                   E2=float(E2.mean()), E2_range=float(E2.max()-E2.min()),
                   E3=float(E3.mean()),
                   E1_closed=cE1, E2_closed=cE2,
                   B=float(bE3[1]), A=float(bE3[0]), E3_resid=mres, E3_r2=r2E3,
                   E3_range=float(E3.max()-E3.min()),
                   T3mean=float(T3.mean()), T3sd=float(T3.std(ddof=1)),
                   bp_log_pf=float(blp[1]), r2_log_pf=r2lp,
                   bp_raw=float(bp[1]), r2_raw=r2p,
                   bk_log_raw=float(blr[1]), r2_log_raw=r2lr,
                   cross_pf=float(bpf[1]), r2_cross_pf=r2pf,
                   Xp_mean=float(Xp.mean()), Xr_mean=float(Xr.mean()))
        out['%d_%d'%(d,n)] = rec
        print('d=%d n=%3d G=%4d E1 %.6f (closed %.6f, range %.1e) E2-range %.1e' % (d,n,D['G'],rec['E1'],cE1,rec['E1_range'],rec['E2_range']))
        print('   E3 = %.4f %+.5f*T3  resid %.1e R2 %.6f | E3 range %.3f / T3 range %.2f' % (
            rec['A'], rec['B'], mres, r2E3, rec['E3_range'], T3.max()-T3.min()))
        print('   log Xpf slope %+.4f (R2 %.3f) | Xpf slope %+.3f (R2 %.3f) | log Xraw slope %+.4f (R2 %.3f) | mean Xpf %.1f Xr %.1f' % (
            rec['bp_log_pf'], r2lp, rec['cross_pf'], r2pf, rec['bk_log_raw'], r2lr, rec['Xp_mean'], rec['Xr_mean']))
    json.dump(out, open(sys.argv[1],'w'))
    print('WROTE', sys.argv[1])

if __name__=='__main__':
    main()
