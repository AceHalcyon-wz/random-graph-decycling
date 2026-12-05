r"""r1684_u6an.py : test the R1641 prediction r_6 = #U_6 - 3 = 6 on the j=6 union spectra.
usage: r1684_u6an.py outjson <files...>   (or 'all' to glob logs/r1683_*.json)"""
import sys, json, glob, itertools, math
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
COORD = ['T3', 'C4', 'C5', 'N5', 'N6', 'BOW', 'C6', 'P6', 'TR6']

def vrank(M, tol=1e-8):
    Mc = M - M.mean(0)
    s = np.linalg.svd(Mc, compute_uv=False)
    if s.size == 0 or s[0] <= 0: return 0
    return int((s > tol * s[0]).sum())

def resid_rel(y, X):
    y = np.asarray(y, float); X = np.asarray(X, float)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    return float(np.abs(r).max() / max(np.abs(y).max(), 1e-300)), float(np.sqrt((r ** 2).mean()) / max(np.sqrt((y ** 2).mean()), 1e-300))

def main():
    out = sys.argv[1]
    files = sorted(glob.glob('D:/Users/15272/Desktop/AI4MATH/logs/r1683_*.json')) if len(sys.argv) < 3 or sys.argv[2] == 'all' else sys.argv[2:]
    res = {}
    for p in files:
        if p.endswith('u6an.json'): continue
        D = json.load(open(p))
        d, n, G, m, k = D['d'], D['n'], D['G'], D['m'], D['k']
        R = D['rows']
        U6 = np.array([[r['U'][5][u] for u in range(4, 13)] for r in R], float)
        co = np.array([[r[c] for c in COORD] for r in R], float)
        E6 = np.array([r['F'][5] for r in R], float)
        print('== %s  d=%d n=%d G=%d m=%d k=%d' % (p.split('/')[-1], d, n, G, m, k))
        # structural zeros
        var = U6.var(0)
        zero = [u for i, u in enumerate(range(4, 13)) if var[i] == 0]
        print('   zero-variance U6 columns:', zero, ' per-col mean:', [round(x, 1) for x in U6.mean(0)])
        # rank of U6 / coords / union, intersection
        rU, rC = vrank(U6), vrank(co)
        rB = vrank(np.column_stack([U6, co]))
        inter = rU + rC - rB
        # bound: 3 constant moments + structural zeros
        rowsC = [[1.0] * 9, [float(u) for u in range(4, 13)], [float(u * (u - 1)) for u in range(4, 13)]]
        rowsC += [[1.0 if u == z else 0.0 for u in range(4, 13)] for z in zero]
        bound = 9 - vrank(np.array(rowsC))
        print('   rank U6=%d  rank coords=%d  rank union=%d  intersection=%d   bound(9-3-zero)=%d  equals=%s' % (
            rU, rC, rB, inter, bound, rU == bound))
        # E6 closure
        r0, q0 = resid_rel(E6, np.column_stack([np.ones(G), co]))
        rS, qS = resid_rel(E6, np.column_stack([np.ones(G), U6]))
        print('   E6 vs (1,coords): max_rel=%.2e rms_rel=%.2e | vs (1,U6): %.2e / %.2e' % (r0, q0, rS, qS))
        base = np.column_stack([np.ones(G), co])
        singles = {}
        for i, u in enumerate(range(4, 13)):
            if var[i] == 0:
                singles[u] = None; continue
            singles[u] = resid_rel(E6, np.column_stack([base, U6[:, i]]))[0]
        print('   single completion max_rel:', {u: ('%.1e' % v if v is not None else 'zero') for u, v in singles.items()})
        pairs = {}
        for (i, j) in itertools.combinations(range(9), 2):
            if var[i] == 0 or var[j] == 0: continue
            pairs[(4 + i, 4 + j)] = resid_rel(E6, np.column_stack([base, U6[:, i], U6[:, j]]))[0]
        best2 = sorted(pairs.items(), key=lambda t: t[1])[:4]
        print('   best pairs:', [(p, '%.1e' % v) for p, v in best2], ' worst:', '%.1e' % max(pairs.values()))
        trips = {}
        for (i, j, l) in itertools.combinations(range(9), 3):
            if var[i] == 0 or var[j] == 0 or var[l] == 0: continue
            trips[(4 + i, 4 + j, 4 + l)] = resid_rel(E6, np.column_stack([base, U6[:, i], U6[:, j], U6[:, l]]))[0]
        best3 = sorted(trips.items(), key=lambda t: t[1])[:4]
        print('   best triples:', [(p, '%.1e' % v) for p, v in best3], ' nclose(<=1e-10):', sum(1 for v in trips.values() if v <= 1e-10), '/', len(trips))
        # residual pattern of each U6 column against coords (normalized to the last nonzero entry)
        res_um = []
        Xc = np.column_stack([np.ones(G), co])
        for i, u in enumerate(range(4, 13)):
            if var[i] == 0:
                res_um.append(0.0); continue
            beta, *_ = np.linalg.lstsq(Xc, U6[:, i], rcond=None)
            res_um.append(float((U6[:, i] - Xc @ beta).mean()))
        print('   column residual vs coords (u=4..12):', ['%.4f' % x for x in res_um])
        res[p] = dict(d=d, n=n, G=G, m=m, k=k, zero=zero, rU=rU, rC=rC, rB=rB, inter=inter, bound=bound,
                      E6_coords=[r0, q0], E6_U6=[rS, qS],
                      singles={str(u): v for u, v in singles.items()},
                      best2=[[list(p), v] for p, v in best2], best3=[[list(p), v] for p, v in best3],
                      nclose3=sum(1 for v in trips.values() if v <= 1e-10), ntrips=len(trips),
                      colres=res_um)
    json.dump(res, open(out, 'w'), indent=1)
    print('WROTE', out)

if __name__ == '__main__':
    main()
