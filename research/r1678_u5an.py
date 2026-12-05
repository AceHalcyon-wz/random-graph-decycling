r"""r1678_u5an.py : analysis of r1677 outputs.
(1) identity E[(e(S))_j] = j! sum_u c_u U_u^(j): check for j=5 (and j<=4 via closed forms);
(2) rank / span of the exact 5-edge union spectrum vs the nine standard coordinates;
(3) minimal completing statistic: does adding ONE U_u make E5 exactly affine?
usage: r1678_u5an.py"""
import json, sys, itertools
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')

def fall(x):
    return np.prod([x - t for t in range(6) if t != 0]) if False else None

def dfact(k, u):
    p = 1
    for t in range(u):
        p *= (k - t)
    return p

def analyze(path):
    D = json.load(open(path))
    d, n, k, G = D['d'], D['n'], D['k'], D['G']
    rows = D['rows']
    c = {}
    for u in range(5, 11):
        c[u] = dfact(k, u) / dfact(n, u)
    # identity check: E5 = 120 * sum c_u U_u
    err = []
    for r in rows:
        pred = 120.0 * sum(c[u] * r['U'][u - 5] for u in range(5, 11))
        ex = r['E'][4]
        err.append(pred / ex - 1.0)
    err = np.array(err)
    print('== %s (d=%d n=%d G=%d m=%d k=%d)' % (path, d, n, G, rows[0]['m'], k))
    print('   identity j=5 : max|rel dev| = %.3e   rms = %.3e' % (np.abs(err).max(), np.sqrt((err**2).mean())))
    # E1,E2 closed forms
    mE = rows[0]['m']
    e1 = np.array([r['E'][0] for r in rows]); e2 = np.array([r['E'][1] for r in rows])
    cf1 = mE * dfact(k, 2) / dfact(n, 2)
    print('   E1 closed form rel dev max = %.3e' % np.abs(e1 / cf1 - 1).max())
    # design matrix: nine standard coords (+const)
    names = ['T3', 'C4', 'C5', 'N5', 'N6', 'BOW', 'C6', 'P6', 'TR6']
    X = np.column_stack([np.ones(G)] + [np.array([r[nm] for r in rows], float) for nm in names])
    U = np.column_stack([np.array([r['U'][u - 5] for r in rows], float) for u in range(5, 11)])
    E = np.column_stack([np.array([r['E'][j] for r in rows], float) for j in range(5)])
    def fit_res(Xm, y):
        beta, *_ = np.linalg.lstsq(Xm, y, rcond=None)
        res = y - Xm @ beta
        rel = np.abs(res) / np.abs(y).max()
        return beta, res, rel
    print('   --- 9-coordinate fit ---')
    for j in range(5):
        beta, res, rel = fit_res(X, E[:, j])
        print('     E%d: max|res|/max = %.3e  rms/max = %.3e' % (j + 1, rel.max(), np.sqrt((rel**2).mean())))
    print('   --- per-U residuals against the 9 coordinates (exact integers) ---')
    for i, u in enumerate(range(5, 11)):
        beta, res, rel = fit_res(X, U[:, i])
        print('     U_%d: max|res| = %8.3f  rel-to-max = %.3e' % (u, np.abs(res).max(), rel.max()))
    # varying rank of the union spectrum and of the coordinates
    def vrank(M, tol=1e-8):
        Mc = M - M.mean(0)
        s = np.linalg.svd(Mc, compute_uv=False)
        return int((s > tol * s[0]).sum()), s
    rU, sU = vrank(U); rX, sX = vrank(X[:, 1:])
    print('   varying rank: U^(5) = %d (sv=%s)' % (rU, np.round(sU[:6], 2)))
    print('                 9 coords = %d (sv=%s)' % (rX, np.round(sX[:9], 2)))
    rXU, _ = vrank(np.column_stack([X[:, 1:], U]))
    print('   varying rank: coords + U^(5) = %d' % rXU)
    # minimal completing statistic: add one U_u (or one at a time) and refit E5
    print('   --- completing E5 by adding one union-spectrum number ---')
    best = []
    for i, u in enumerate(range(5, 11)):
        beta, res, rel = fit_res(np.column_stack([X, U[:, i]]), E[:, 4])
        best.append((rel.max(), u))
        print('     +U_%d : max|res|/max = %.3e' % (u, rel.max()))
    print('     best single addition: U_%d (rel %.3e)' % (best[np.argmin([b[0] for b in best])][1], min(b[0] for b in best)))
    # add the residual direction of U: i.e. can (T3,C4) alone close E4?
    X4 = X[:, :3]
    beta, res, rel = fit_res(X4, E[:, 3])
    print('   E4 with (1,T3,C4): max|rel| = %.3e' % rel.max())
    beta, res, rel = fit_res(X4, E[:, 4])
    print('   E5 with (1,T3,C4): max|rel| = %.3e' % rel.max())
    return dict(path=path, d=d, n=n, G=G, id5=float(np.abs(err).max()), rankU=rU, rankX=rX,
                relE=[float(np.abs(fit_res(X, E[:, j])[2]).max()) for j in range(5)],
                Ures=[float(np.abs(fit_res(X, U[:, i])[1]).max()) for i in range(6)],
                singles={u: float(max(r[0] for r in best if r[1] == u)) for u in range(5, 11)})

if __name__ == '__main__':
    paths = sys.argv[1:]
    out = {}
    for p in paths:
        out[p] = analyze(p)
    json.dump(out, open('D:/Users/15272/Desktop/AI4MATH/logs/r1678_u5an.json', 'w'), indent=1)
    print('WROTE logs/r1678_u5an.json')
