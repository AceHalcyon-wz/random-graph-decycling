r"""r1661_m4fit.py : which graph coordinate carries the 4th moment?
For each (d,n) scan file, fit E4 (and E3, E5 as controls) on nested coordinate sets
{1,T3}, {1,T3,T4}, {1,T3,T4,K4} and report residual rms / max in absolute and
relative units, plus coefficients.  Exact affinity => residual ~1e-12 * scale.
usage: r1661_m4fit.py [glob]   (default logs/r1660_d*.json)
"""
import glob, json, sys
import numpy as np

def ols(X, y):
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    return beta, r

def fit_report(y, C, names):
    n = len(y)
    cols = [np.ones(n)] + [C[:, j] for j in range(C.shape[1])]
    out = []
    for k in range(1, len(cols) + 1):
        X = np.column_stack(cols[:k])
        beta, r = ols(X, y)
        ss = float(np.sum(r * r)); rms = float(np.sqrt(ss / n)); mx = float(np.max(np.abs(r)))
        scale = float(np.sqrt(np.mean(y * y)))
        out.append(dict(k=k, cols=['1'] + names[:k-1], beta=[float(b) for b in beta],
                        rms=rms, rms_rel=rms / scale, maxabs=mx, maxabs_rel=mx / scale))
    return out

def main():
    pat = sys.argv[1] if len(sys.argv) > 1 else 'logs/r1660_d*.json'
    files = sorted(glob.glob(pat))
    res = []
    for f in files:
        D = json.load(open(f))
        rows = D['rows']
        T3 = np.array([r['T3'] for r in rows], float)
        T4 = np.array([r['T4'] for r in rows], float)
        K4 = np.array([r['K4'] for r in rows], float)
        C = np.column_stack([T3, T4, K4])
        names = ['T3', 'T4', 'K4']
        E = {j: np.array([r['E%d' % j] for r in rows], float) for j in (1, 2, 3, 4, 5)}
        # variance profile of coordinates (is T4/K4 varying at all?)
        rd = dict(file=f, d=D['d'], n=D['n'], G=D['G'], k=D['k'],
                  sd=dict(T3=float(np.std(T3)), T4=float(np.std(T4)), K4=float(np.std(K4))),
                  mean=dict(T3=float(np.mean(T3)), T4=float(np.mean(T4)), K4=float(np.mean(K4))))
        for j in (3, 4, 5):
            rd['E%d' % j] = dict(mean=float(np.mean(E[j])), sd=float(np.std(E[j])),
                                 fit=fit_report(E[j], C, names))
        res.append(rd)
        print('--- d=%d n=%d G=%d sd(T3)=%.3f sd(T4)=%.3f sd(K4)=%.3f | E4 mean=%.4f sd=%.4f' % (
            D['d'], D['n'], D['G'], rd['sd']['T3'], rd['sd']['T4'], rd['sd']['K4'],
            rd['E4']['mean'], rd['E4']['sd']), flush=True)
        for j in (3, 4, 5):
            for fr in rd['E%d' % j]['fit']:
                print('   E%d ~ %-10s rms=%9.2e (rel %.2e) max=%9.2e (rel %.2e) | beta=%s' % (
                    j, '+'.join(fr['cols']), fr['rms'], fr['rms_rel'], fr['maxabs'],
                    fr['maxabs_rel'], ' '.join('%+.6f' % b for b in fr['beta'])), flush=True)
    json.dump(res, open('logs/r1661_m4fit.json', 'w'))
    print('WROTE logs/r1661_m4fit.json (%d files)' % len(res), flush=True)

if __name__ == '__main__':
    main()
