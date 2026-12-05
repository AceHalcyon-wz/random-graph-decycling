import json, math, itertools
import numpy as np

def ols(y, cols):
    n = len(y); X = np.column_stack([np.ones(n)] + cols)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    return float(np.max(np.abs(r)) / math.sqrt(float(np.mean(y*y))))

D = json.load(open('logs/r1674_d4_n18.json'))
rows = D['rows']
g = lambda k: np.array([r[k] for r in rows], float)
T3, C4, C5, N5, N6, BOW, C6, P6, TR6 = g('T3'), g('C4'), g('C5'), g('N5'), g('N6'), g('BOW'), g('C6'), g('P6'), g('TR6')
y = g('E5')
base = [T3, C4]
quads = [T3*T3, T3*C4, C4*C4, T3*N5, C4*N5, T3*BOW, C4*BOW, BOW*BOW, T3*C5, T3*C6]
names = ['T3^2','T3C4','C4^2','T3N5','C4N5','T3BOW','C4BOW','BOW^2','T3C5','T3C6']
print('base (T3,C4): %.2e' % ols(y, base))
for i, nm in enumerate(names):
    print('  +%-7s rel=%.2e' % (nm, ols(y, base + [quads[i]])))
print('  +all quads rel=%.2e' % ols(y, base + quads))
print('  +all quads + (C5,N5,N6,BOW,C6,P6,TR6) rel=%.2e' % ols(y, base + quads + [C5, N5, N6, BOW, C6, P6, TR6]))
# which single added term helps most when also having C5,N5,N6,BOW,C6
core = base + [C5, N5, N6, BOW, C6, P6, TR6]
print('core(9): %.2e' % ols(y, core))
for i, nm in enumerate(names):
    v = ols(y, core + [quads[i]])
    if v < 5.2e-7:
        print('  core+%-7s rel=%.2e  <-- improves' % (nm, v))
