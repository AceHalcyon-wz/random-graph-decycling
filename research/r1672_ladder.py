import glob, json, math
import numpy as np

def ols(y, cols):
    n = len(y)
    X = np.column_stack([np.ones(n)] + cols)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    scale = math.sqrt(float(np.mean(y*y)))
    return beta, float(np.max(np.abs(r))), float(np.max(np.abs(r))/scale)

print('=== E4 ~ (T3, C4) with C4 = T4_rings + 3*K4_rings  [clean convention] ===')
for f in sorted(glob.glob('logs/r1663_d*.json')):
    D = json.load(open(f)); rows = D['rows']
    T3 = np.array([r['T3'] for r in rows], float)
    T4 = np.array([r['T4'] for r in rows], float)
    K4 = np.array([r['K4'] for r in rows], float)
    C4 = T4 + 3*K4
    E4 = np.array([r['E4'] for r in rows], float)
    b2, mx2, rel2 = ols(E4, [T3, C4])
    b3, mx3, rel3 = ols(E4, [T3, C4, K4])
    print('  d=%d n=%d G=%d | (T3,C4): maxrel=%.2e beta=%s | (+K4): maxrel=%.2e betaK4=%+.3e' % (
        D['d'], D['n'], len(rows), rel2, ' '.join('%+.6f' % x for x in b2), rel3, b3[3]))

print('=== E5 ~ (T3, C4, C5) etc. ===')
for f in sorted(glob.glob('logs/r1666_d*.json')):
    D = json.load(open(f)); rows = D['rows']
    T3 = np.array([r['T3'] for r in rows], float)
    C4 = np.array([r['T4'] + 3*r['K4'] for r in rows], float)
    C5 = np.array([r['C5'] for r in rows], float)
    Dm = np.array([r['Dm'] for r in rows], float)
    K4 = np.array([r['K4'] for r in rows], float)
    E5 = np.array([r['E5'] for r in rows], float)
    out = []
    for nm, cols in [('T3', [T3]), ('T3,C4', [T3, C4]), ('T3,C4,C5', [T3, C4, C5]),
                     ('T3,C4,C5,Dm', [T3, C4, C5, Dm])]:
        b, mx, rel = ols(E5, cols)
        out.append('%s:%.2e' % (nm, rel))
    print('  d=%d n=%d G=%d | %s' % (D['d'], D['n'], len(rows), '  '.join(out)))
