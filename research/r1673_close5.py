import glob, json, math, itertools, sys
import numpy as np

def ols(y, cols):
    n = len(y); X = np.column_stack([np.ones(n)] + cols)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    return beta, float(np.max(np.abs(r)) / math.sqrt(float(np.mean(y*y))))

CANDS = ['T3', 'C4', 'C5', 'N5', 'N6']
def feats(D, r):
    T3 = float(r['T3']); T4 = float(r['T4']); K4 = float(r['K4'])
    C4 = T4 + 3*K4; N6 = K4/3.0
    N5 = float(r['Dm']) + 4*K4
    return dict(T3=T3, C4=C4, C5=float(r['C5']), N5=N5, N6=N6)

print('=== E5 closure: search over subsets of {T3,C4,C5,N5,N6} ===')
for f in sorted(glob.glob('logs/r1666_d*.json')):
    D = json.load(open(f)); rows = D['rows']
    F = [feats(D, r) for r in rows]
    y = np.array([r['E5'] for r in rows], float)
    res = []
    for k in range(1, 6):
        best = None
        for sub in itertools.combinations(CANDS, k):
            cols = [np.array([fi[c] for fi in F], float) for c in sub]
            b, rel = ols(y, cols)
            if best is None or rel < best[1]:
                best = (sub, rel)
        res.append('%s=%.2e' % ('+'.join(best[0]), best[1]))
    print('  d=%d n=%2d G=%3d | %s' % (D['d'], D['n'], len(rows), '   '.join(res)))

print('=== E4 closure: is {T3,C4} really enough (search all subsets) ===')
for f in sorted(glob.glob('logs/r1666_d*.json')):
    D = json.load(open(f)); rows = D['rows']
    F = [feats(D, r) for r in rows]
    y = np.array([r['E4'] for r in rows], float)
    line = []
    for sub in [('T3',), ('C4',), ('T3','C4'), ('T3','C4','N5'), ('T3','C4','C5'), ('C4','N5')]:
        cols = [np.array([fi[c] for fi in F], float) for c in sub]
        b, rel = ols(y, cols)
        line.append('%s=%.1e' % ('+'.join(sub), rel))
    print('  d=%d n=%2d | %s' % (D['d'], D['n'], '  '.join(line)))
