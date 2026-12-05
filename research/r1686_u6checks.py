r"""r1686_u6checks.py : extra checks/numbers for R1642.
(a) exact identity U_4^(6) = N_6 (= #K4) per graph;
(b) which triples of spectral columns close E[(A)_6] beyond the nine coords (test the u=4 hypothesis);
(c) the exact j=6 coefficient table 720*c_u and the contribution shares.
usage: r1686_u6checks.py outjson"""
import sys, json, glob, itertools, math
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
COORD = ['T3', 'C4', 'C5', 'N5', 'N6', 'BOW', 'C6', 'P6', 'TR6']
US = list(range(4, 13))

def rres(y, X):
    y = np.asarray(y, float); X = np.asarray(X, float)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    return float(np.abs(r).max() / max(np.abs(y).max(), 1e-300))

def main():
    out = sys.argv[1] if len(sys.argv) > 1 else 'D:/Users/15272/Desktop/AI4MATH/logs/r1686_u6checks.json'
    tot = {}
    for p in sorted(glob.glob('D:/Users/15272/Desktop/AI4MATH/logs/r1683_*.json')):
        D = json.load(open(p)); d, n, G, m, k = D['d'], D['n'], D['G'], D['m'], D['k']
        R = D['rows']
        U6 = np.array([[r['U'][5][u] for u in US] for r in R], float)
        co = np.array([[r[c] for c in COORD] for r in R], float)
        E6 = np.array([r['F'][5] for r in R], float)
        N6 = np.array([r['N6'] for r in R], float)
        dev = np.abs(U6[:, 0] - N6).max()
        print('== %s d=%d n=%d G=%d' % (p.split('/')[-1], d, n, G))
        print('   (a) U_4^(6) - N_6 : max|dev| = %g ; #graphs with K4 = %d ; K4 total = %d' % (
            dev, int((N6 > 0).sum()), int(N6.sum())))
        X = np.column_stack([np.ones(G), co])
        base = rres(E6, X)
        var = U6.var(0)
        nz = [i for i in range(9) if var[i] > 0]
        fails, closes = [], []
        for trip in itertools.combinations(nz, 3):
            r = rres(E6, np.column_stack([X, U6[:, list(trip)]]))
            (closes if r <= 1e-10 else fails).append((tuple(US[i] for i in trip), r))
        print('   (b) baseline rel=%.2e ; triples closing=%d failing=%d' % (base, len(closes), len(fails)))
        if fails:
            print('       failing triples:', [t for t, _ in fails][:30])
            print('       max rel among failures: %.2e' % max(r for _, r in fails))
        if closes:
            print('       closing triples (first 8):', [(t, '%.1e' % r) for t, r in closes[:8]])
        # does every failing triple contain u=4?
        allc = [t for t, _ in closes]; allf = [t for t, _ in fails]
        print('       every failing triple contains u=4? %s ; any closing triple contains u=4? %s' % (
            all(4 in t for t in allf) if allf else 'n/a', any(4 in t for t in allc) if allc else 'n/a'))
        # (c) coefficient table for j=6
        c = [(k - i) / (n - i) for i in range(0, 6)]
        coeff = [720.0 * (math.prod([k - i for i in range(u)]) / math.prod([n - i for i in range(u)])) for u in US]
        Umean = U6.mean(0)
        contrib = [coeff[i] * Umean[i] for i in range(9)]
        ssum = sum(contrib)
        print('   (c) 720c_u =', ['%.4f' % x for x in coeff])
        print('       U6 mean =', ['%.1f' % x for x in Umean])
        print('       contrib share =', ['%.3f' % (x / ssum) for x in contrib], ' sum=%.2f  E6 mean=%.2f' % (ssum, E6.mean()))
        tot[p] = dict(d=d, n=n, G=G, m=m, k=k, U4dev=float(dev), nK4=int((N6 > 0).sum()), K4tot=int(N6.sum()),
                      base=base, nclose=len(closes), nfail=len(fails),
                      fails=[[list(t), r] for t, r in fails], closes=[[list(t), r] for t, r in closes],
                      coeff720=coeff, U6mean=Umean.tolist(), contrib=[x / ssum for x in contrib], E6mean=float(E6.mean()))
    json.dump(tot, open(out, 'w'), indent=1)
    print('WROTE', out)

if __name__ == '__main__':
    main()
