r"""r1695_close.py : exhaustive minimal-column closure search for j=5..8 (R1643).
usage: r1695_close.py file.json ...   -> prints best residual per size and first closing combos.
"""
import sys, json, itertools
import numpy as np
NINE = ['T3','C4','C5','N5','N6','BOW','C6','P6','TR6']

def scale(A):
    A = np.asarray(A, float)
    if A.ndim == 1: A = A[:, None]
    sd = A.std(axis=0); sd[sd == 0] = 1.0
    return (A - A.mean(axis=0)) / sd

def rel(M, y):
    X = np.column_stack([np.ones(len(y))] + [M[:, i] for i in range(M.shape[1])])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ beta
    return float(np.abs(res).max() / np.abs(y).max())

def main():
    for path in sys.argv[1:]:
        d = json.load(open(path)); rows = d['rows']; G = len(rows)
        C = scale(np.array([[r[c] for c in NINE] for r in rows], float))
        F = np.array([r['F'] for r in rows], float)
        print('===', path, 'n=%d d=%d G=%d' % (d['n'], d['d'], G))
        for j in range(5, d.get('JMAX', 8) + 1):
            U = np.array([r['U'][j - 1] for r in rows], float)
            rng = U.max(axis=0) - U.min(axis=0)
            eff = [u for u in range(U.shape[1]) if rng[u] > 0]
            cols = scale(U[:, eff])
            base = rel(C, F[:, j - 1])
            best = {}
            for size in range(1, min(len(eff), 6) + 1):
                br = 1e9; bcomb = None; nclose = 0
                for comb in itertools.combinations(range(len(eff)), size):
                    rr = rel(np.column_stack([C, cols[:, list(comb)]]), F[:, j - 1])
                    if rr < br: br, bcomb = rr, comb
                    if rr < 1e-10: nclose += 1
                best[size] = (br, [eff[i] for i in bcomb], nclose)
                if nclose > 0: break
            msg = '  j=%d base_rel=%.2e  ' % (j, base)
            for size in sorted(best):
                br, comb, nc = best[size]
                msg += 'size%d: best=%.1e comb=%s nclose=%d | ' % (size, br, comb, nc)
            print(msg)

if __name__ == '__main__':
    main()
