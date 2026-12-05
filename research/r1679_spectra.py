r"""r1679_spectra.py : full analysis of r1677 union-spectrum outputs; writes logs/r1679_spectra.json.
Checks and quantities:
  A. two exact spectrum constraints (sum U = C(m,j); sum u U = n[C(m,j)-C(m-d,j)]);
  B. the exact identity E[(e(S))_j] = j! sum_u c_u U_u^(j) for j=1..5;
  C. the varying-rank ladder of U^(j), with the theoretical bound (#u - 2);
  D. how many directions of U^(5) the nine standard coordinates capture, and the residual of
     E[(e)_5] against the nine coordinates (the 'missing' magnitude);
  E. minimal completion: nine coordinates + ONE spectrum entry closes E[(e)_5] exactly?
usage: r1679_spectra.py <json> [<json> ...]"""
import json, sys, math
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
NAMES = ['T3', 'C4', 'C5', 'N5', 'N6', 'BOW', 'C6', 'P6', 'TR6']

def dfact(k, u):
    p = 1
    for t in range(u):
        p *= (k - t)
    return p

def umin(j):
    u = 1
    while u * (u - 1) // 2 < j:
        u += 1
    return u

def fit_res(X, y):
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ beta
    return beta, res, float(np.abs(res).max() / max(np.abs(y).max(), 1e-300))

def vrank(M, tol=1e-8):
    Mc = M - M.mean(0)
    s = np.linalg.svd(Mc, compute_uv=False)
    return int((s > tol * max(s[0], 1e-300)).sum()), np.round(s, 3)

def analyze(path):
    D = json.load(open(path))
    d, n, k, G, m = D['d'], D['n'], D['k'], D['G'], D['m']
    rows = D['rows']
    out = dict(path=path, d=d, n=n, G=G, m=m, k=k)
    print('== %s  d=%d n=%d G=%d m=%d k=%d' % (path, d, n, G, m, k))
    cdev = np.abs(np.array([r['chk'] for r in rows], float)).max()
    print('   A. spectrum constraints: max dev = %.3e' % cdev)
    out['constraint_dev'] = float(cdev)
    ident = {}
    for j in range(1, 6):
        dev = []
        for r in rows:
            csum = sum(dfact(k, u) / dfact(n, u) * r['U'][j - 1][u] for u in range(umin(j), 2 * j + 1))
            pred = math.factorial(j) * csum
            dev.append(pred / r['F'][j - 1] - 1.0)
        ident[j] = float(np.abs(dev).max())
    print('   B. identity devs j=1..5: ' + ' '.join('%.1e' % ident[j] for j in range(1, 6)))
    out['identity'] = ident
    coef = {}
    for j in range(1, 6):
        coef[j] = {u: math.factorial(j) * dfact(k, u) / dfact(n, u) for u in range(umin(j), 2 * j + 1)}
    out['coef'] = coef
    print('   C. rank ladder:')
    ranks = {}
    for j in range(1, 6):
        us = list(range(umin(j), 2 * j + 1))
        M = np.column_stack([np.array([r['U'][j - 1][u] for r in rows], float) for u in us])
        rk, sv = vrank(M)
        ranks[j] = dict(rank=rk, bound=len(us) - 2, ncols=len(us), umin=us[0], sv=sv.tolist())
        print('      j=%d u=%d..%d cols=%d rank=%d bound=%d sv=%s' % (j, us[0], us[-1], len(us), rk, len(us) - 2, sv[:7]))
    out['ranks'] = ranks
    X = np.column_stack([np.ones(G)] + [np.array([r[nm] for r in rows], float) for nm in NAMES])
    Xc = X[:, 1:]
    u5 = list(range(umin(5), 11))
    U5 = np.column_stack([np.array([r['U'][4][u] for r in rows], float) for u in u5])
    F = [np.array([r['F'][jj] for r in rows], float) for jj in range(5)]
    rX, _ = vrank(Xc); rU, _ = vrank(U5); rXU, _ = vrank(np.column_stack([Xc, U5]))
    inter = rX + rU - rXU
    print('   D. ranks: coords %d, U^(5) %d, together %d ⟹ intersection %d, missing %d' % (rX, rU, rXU, inter, rU - inter))
    out['ranks']['coords'] = rX; out['ranks']['U5'] = rU
    out['ranks']['coords_U5'] = rXU; out['ranks']['inter'] = inter
    _, _, rel9 = fit_res(X, F[4])
    print('   D. E[(e)_5] vs nine coords: max|res|/max = %.3e' % rel9)
    out['E5_nine_coords_rel'] = float(rel9)
    _, _, relst = fit_res(X, F[2]); out['E3_nine_coords_rel'] = float(relst)
    _, _, relU = fit_res(U5, F[4]); out['E5_spectrum_rel'] = float(relU)
    _, _, relE4 = fit_res(np.column_stack([X[:, :3], X[:, 3]]), F[3])
    _, _, relE4b = fit_res(np.column_stack([np.ones(G), np.array([r['T3'] for r in rows], float), np.array([r['C4'] for r in rows], float)]), F[3])
    print('   E. E[(e)_4] vs (1,T3,C4): %.3e ; E[(e)_3] vs (1,T3): %.3e' % (relE4b, fit_res(np.column_stack([np.ones(G), np.array([r['T3'] for r in rows], float)]), F[2])[2]))
    out['E4_T3C4_rel'] = float(relE4b)
    out['E3_T3_rel'] = float(fit_res(np.column_stack([np.ones(G), np.array([r['T3'] for r in rows], float)]), F[2])[2])
    print('   D. per-entry residual of U^(5) vs nine coords:')
    ures = {}
    for i, u in enumerate(u5):
        _, res, rel = fit_res(X, U5[:, i])
        ures[u] = float(np.abs(res).max())
        print('      U_%d: max|res| = %.3f (%.2e of max)' % (u, ures[u], rel))
    out['U5_res_vs_coords'] = ures
    print('   E. E[(e)_5] closed by nine coords + ONE entry:')
    single = {}
    for i, u in enumerate(u5):
        _, _, rel = fit_res(np.column_stack([X, U5[:, i]]), F[4])
        single[u] = float(rel)
        print('      +U_%d: %.3e' % (u, rel))
    out['single_completion'] = single
    out['coef120'] = {u: coef[5][u] for u in u5}
    out['Umean'] = {u: float(np.mean([r['U'][4][u] for r in rows])) for u in u5}
    out['F5mean'] = float(F[4].mean())
    return out

if __name__ == '__main__':
    paths = sys.argv[1:]
    out = {}
    for p in paths:
        out[p] = analyze(p)
    json.dump(out, open('D:/Users/15272/Desktop/AI4MATH/logs/r1679_spectra.json', 'w'), indent=1)
    print('WROTE logs/r1679_spectra.json')
