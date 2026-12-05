r"""r1690_u78an.py : analysis of the j=7/j=8 union-spectrum datasets (R1643).
For each family: chk residuals; per-j effective columns, bound (effcols-3), measured rank, two-constraint bound;
nine-coord rank and intersection with span(U^(j)); functional closure of E[(A)_j] on coords, and the minimal
number of extra spectral coordinates needed; exact 7!/8! coefficient tables and contribution shares.
usage: r1690_u78an.py out.json       (reads logs/r1689_*.json)
"""
import sys, json, itertools, math
import numpy as np

NINE = ['T3', 'C4', 'C5', 'N5', 'N6', 'BOW', 'C6', 'P6', 'TR6']

def matrank(A, tol=1e-9):
    A = np.asarray(A, float)
    if A.size == 0: return 0
    A = A - A.mean(axis=0)
    s = np.linalg.svd(A, compute_uv=False)
    if s.size == 0 or s[0] == 0: return 0
    return int((s > tol * s[0]).sum())

def matrank_nc(A, tol=1e-9):
    A = np.asarray(A, float)
    if A.size == 0: return 0
    s = np.linalg.svd(A, compute_uv=False)
    if s.size == 0 or s[0] == 0: return 0
    return int((s > tol * s[0]).sum())

def scale(A):
    A = np.asarray(A, float)
    if A.ndim == 1: A = A[:, None]
    sd = A.std(axis=0); sd[sd == 0] = 1.0
    return (A - A.mean(axis=0)) / sd

def rel_resid(M, y):
    """max |residual| / max|y| of OLS fit y ~ M (with intercept)."""
    M = np.asarray(M, float); y = np.asarray(y, float)
    X = np.column_stack([np.ones(len(y))] + [M[:, i] for i in range(M.shape[1])] if M.ndim > 1 else [np.ones(len(y)), M])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ beta
    return float(np.max(np.abs(res)) / max(np.max(np.abs(y)), 1e-300))

def analyze(path):
    d = json.load(open(path))
    rows = d['rows']; G = len(rows); n = d['n']; k = d['k']; m = d['m']; JMAX = d.get('JMAX', 8)
    out = dict(path=path, d=d['d'], n=n, k=k, m=m, G=G, JMAX=JMAX)
    chk = np.array([r['chk'] for r in rows], float)                      # (G,JMAX,3)
    out['chk_max'] = float(np.max(np.abs(chk))) if chk.size else 0.0
    out['chk_per_j'] = [float(np.max(np.abs(chk[:, j]))) for j in range(JMAX)]
    U = [np.array([r['U'][j] for r in rows], float) for j in range(JMAX)]  # U[j] shape (G, 2(j+1)+1)
    F = np.array([r['F'] for r in rows], float)                          # (G, JMAX)
    coords = scale(np.array([[r[c] for c in NINE] for r in rows], float))
    rc = matrank(coords)
    out['rank_coords'] = rc
    ladder = []
    for j in range(JMAX):
        Uj = U[j]
        rng = Uj.max(axis=0) - Uj.min(axis=0)
        eff = [u for u in range(Uj.shape[1]) if rng[u] > 0]
        cols = scale(Uj[:, eff])
        rU = matrank(cols)
        rU_nc = matrank_nc(cols)
        merged = matrank(np.column_stack([coords, cols]))
        # closure of F[:,j] on coords (+ intercept)
        rr_coords = rel_resid(coords, F[:, j])
        # residual dimension by rank
        tgt = scale(F[:, j][:, None])
        r_with = matrank(np.column_stack([coords, tgt]))
        extra_dim = r_with - rc
        # minimal subset of effective spectral columns that closes the fit
        best = None
        if extra_dim > 0:
            found = None
            for size in range(1, min(extra_dim + 2, len(eff)) + 1):
                for comb in itertools.combinations(eff, size):
                    rr = rel_resid(np.column_stack([coords, cols[:, [eff.index(c) for c in comb]]]), F[:, j])
                    if rr < 1e-10:
                        found = dict(size=size, comb=list(comb), rel=rr); break
                if found: break
            best = found
        ladder.append(dict(j=j + 1, cols=[u for u in range(Uj.shape[1])], eff=eff, ncols=Uj.shape[1],
                           neff=len(eff), rank=rU, rank_nc=rU_nc, bound3=len(eff) - 3, bound2=len(eff) - 2,
                           rank_coords_plus_U=merged, inter=rc + rU - merged,
                           rel_E_on_coords=rr_coords, extra_dim=extra_dim, best_closure=best))
    out['ladder'] = ladder
    # exact coefficient tables for j=7,8: j! c_u
    tabs = {}
    for j in [7, 8]:
        if j > JMAX: continue
        fac = math.factorial(j)
        cu = [fac * math.prod([(k - i) for i in range(u)]) / math.prod([(n - i) for i in range(u)]) if u <= k else 0.0
              for u in range(2 * j + 1)]
        Umean = U[j - 1].mean(axis=0)
        contrib = [fac * cu[u] * Umean[u] for u in range(2 * j + 1)]
        tot = sum(contrib)
        tabs[j] = dict(coef=[float(x) for x in cu], Umean=[float(x) for x in Umean],
                       share=[float(x / tot) if tot else 0.0 for x in contrib], Fmean=float(F[:, j - 1].mean()),
                       Fstd=float(F[:, j - 1].std()))
    out['tabs'] = tabs
    out['Fmean'] = [float(x) for x in F.mean(axis=0)]
    out['Fse'] = [float(x / math.sqrt(G)) for x in F.std(axis=0, ddof=1)]
    return out

def main():
    out = []
    for p in sys.argv[1:]:
        try:
            out.append(analyze(p))
        except Exception as ex:
            out.append(dict(path=p, error=repr(ex)))
    json.dump(out, open('logs/r1690_u78an.json', 'w'))
    for o in out:
        if 'error' in o:
            print('ERR', o['path'], o['error']); continue
        print('=== %s  d=%d n=%d m=%d k=%d G=%d chk_max=%.2e' % (o['path'], o['d'], o['n'], o['m'], o['k'], o['G'], o['chk_max']))
        print('  rank(coords)=%d' % o['rank_coords'])
        print('   j  ncol neff rank bound3 bound2 inter rank(C+U) relE_on_C extra bestClosure')
        for L in o['ladder']:
            bc = L['best_closure']
            bcs = '-' if bc is None else 'size%d %s rel=%.1e' % (bc['size'], bc['comb'], bc['rel'])
            print('  %2d  %3d %4d %4d %5d %5d %5d %8d %10.2e %5d %s' % (L['j'], L['ncols'], L['neff'], L['rank'],
                  L['bound3'], L['bound2'], L['inter'], L['rank_coords_plus_U'], L['rel_E_on_coords'], L['extra_dim'], bcs))
        for j, t in o['tabs'].items():
            print('  j=%d coef(j!c_u)=%s' % (j, ' '.join('%.4f' % x for x in t['coef'])))
            print('       share=%s Fmean=%.3f' % (' '.join('%.4f' % x for x in t['share']), t['Fmean']))
    print('WROTE logs/r1690_u78an.json')

if __name__ == '__main__':
    main()
