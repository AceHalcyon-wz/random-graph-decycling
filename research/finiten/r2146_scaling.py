"""R2146 scaling test: does the top-layer ratio R_top grow with n?

For each (n, c) and 10 seeds: compute R_top = log(N_{kmax-1}/N_{kmax}) and
log N_kmax, then aggregate.  The point: beta^* (c) is a constant, so the slope
half of (U) needs R_top to stay bounded; the discriminating question is whether
R_top grows like const * log n (polynomial count ratio) or stays flat.
"""
import sys
import numpy as np
sys.path.insert(0, 'research/finiten')
from r2146_top import analyze, er_edges

BETA = {3: 44.0, 4: 23.14, 6: 15.97, 8: 16.53, 10: 12.97}


def run(n, c, seeds):
    rs, lns, ks = [], [], []
    for s in seeds:
        E = er_edges(n, c, 1000 * n + 100 * c + s)
        Nk, Hk, Ek, kmax = analyze(n, E)
        k = kmax - 1
        rs.append(np.log(Nk[k] / Nk[kmax]))
        lns.append(np.log(Nk[kmax]))
        ks.append(kmax)
    rs = np.array(rs)
    lns = np.array(lns)
    print(f'n={n:2d} c={c:2d}: Rtop mean={rs.mean():.3f} sd={rs.std():.3f} '
          f'min={rs.min():.3f} max={rs.max():.3f} | logNkmax mean={lns.mean():.3f} '
          f'max={lns.max():.3f} | kmax mean={np.mean(ks):.1f} kmax/n={np.mean(ks)/n:.3f} '
          f'beta*={BETA[c]:.2f} margin={BETA[c]/rs.max():.2f}', flush=True)
    return n, c, rs, lns


if __name__ == '__main__':
    data = []
    for n in (18, 20, 22, 24):
        for c in (3, 6, 10):
            data.append(run(n, c, range(1, 11)))
    print('--- regressions (all seeds pooled) ---', flush=True)
    for c in (3, 6, 10):
        pts = [(n, r) for (n, cc, rs, _) in data if cc == c for r in rs]
        xs = np.array([np.log(p[0]) for p in pts])
        ys = np.array([p[1] for p in pts])
        A = np.vstack([xs, np.ones_like(xs)]).T
        coef, res, rank, sv = np.linalg.lstsq(A, ys, rcond=None)
        print(f'c={c:2d}: slope_vs_logn={coef[0]:.3f} intercept={coef[1]:.3f} '
              f'(R_top = a*log n + b, a>0 means polynomial ratio)', flush=True)
        ns = np.array([p[0] for p in pts], dtype=float)
        A2 = np.vstack([ns, np.ones_like(ns)]).T
        coef2, _, _, _ = np.linalg.lstsq(A2, ys, rcond=None)
        print(f'       slope_vs_n={coef2[0]:.4f} (linear drift per vertex)', flush=True)
