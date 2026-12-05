import json, itertools, math
import numpy as np

def ols(y, cols):
    n = len(y); X = np.column_stack([np.ones(n)] + cols)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    return float(np.max(np.abs(r)) / math.sqrt(float(np.mean(y*y))))

D = json.load(open('logs/r1674_d4_n18.json'))
rows = D['rows']
keys = ['T3', 'C4', 'C5', 'N5', 'N6', 'BOW', 'C6', 'P6', 'TR6']
F = {k: np.array([r[k] for r in rows], float) for k in keys}
print('n=%d G=%d  means: %s' % (D['n'], len(rows), ' '.join('%s=%.2f' % (k, F[k].mean()) for k in keys)))
for tgt in ['E4', 'E5']:
    y = np.array([r[tgt] for r in rows], float)
    print('--- %s (scale %.3e) ---' % (tgt, math.sqrt(float(np.mean(y*y)))))
    for sub in [('T3',), ('T3','C4'), ('T3','C4','C5'), ('T3','C4','N5'), ('T3','C4','N5','N6'),
                ('T3','C4','BOW'), ('T3','C4','N5','BOW'), ('T3','C4','N5','N6','BOW'),
                ('T3','C4','N5','N6','BOW','C6'), ('T3','C4','N5','N6','BOW','C6','P6','TR6'),
                ('T3','C4','N5','N6','BOW','C6','P6','TR6','C5')]:
        rel = ols(y, [F[c] for c in sub])
        print('   %-40s rel=%.2e' % ('+'.join(sub), rel))
