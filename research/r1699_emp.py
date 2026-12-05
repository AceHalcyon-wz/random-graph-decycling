r"""r1699_emp.py : R1644 core comparison - algebraic (moment-ladder) coordinates vs empirical statistical
coordinates on the SAME graphs (same seeds), at n=30 (G=400) and n=15 (G=400).
Sets: T3 | MOMENT9 | MOMENT9+lamn | EMP(=T3,T4r,T5c,ln(1+T6c),lamn) | ALL(MOMENT9+EMP extras)
usage: r1699_emp.py [outjson]
"""
import sys, os, json, glob, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
NINE = ['T3', 'C4', 'C5', 'N5', 'N6', 'BOW', 'C6', 'P6', 'TR6']
EMPX = ['T4r', 'T5c', 'lnT6', 'lamn']
EXTRA = ['T4r', 'T5c', 'lnT6', 'BF', 'lam2', 'lamn']

def load(pat):
    rows = []
    for p in sorted(glob.glob(os.path.join(ROOT, 'logs', pat))):
        d = json.load(open(p))
        for r in d['rows']:
            r = dict(r); r['lnT6'] = math.log(1.0 + r['T6c']); rows.append(r)
    return rows

def X_of(rows, cols):
    return np.array([[float(r[c]) for c in cols] for r in rows], dtype=float)

def decompose(y_x, y_z, X):
    n = len(y_x); Xd = np.hstack([np.ones((n, 1)), X])
    bx, *_ = np.linalg.lstsq(Xd, y_x, rcond=None); bz, *_ = np.linalg.lstsq(Xd, y_z, rcond=None)
    fx = Xd @ bx; fz = Xd @ bz; ex = y_x - fx; ez = y_z - fz
    R2r = 1.0 - np.var(ex) / np.var(y_x); R2p = 1.0 - np.var(ez) / np.var(y_z)
    cL = np.corrcoef(fx, fz)[0, 1] if (np.std(fx) > 1e-14 and np.std(fz) > 1e-14) else 0.0
    rho = np.corrcoef(ex, ez)[0, 1] if (np.std(ex) > 1e-14 and np.std(ez) > 1e-14) else 0.0
    A = math.sqrt(max(R2r, 0.0) * max(R2p, 0.0)) * cL
    B = math.sqrt(max(1 - R2r, 0.0) * max(1 - R2p, 0.0)) * rho
    corr = np.corrcoef(y_x, y_z)[0, 1]
    fr = math.acos(min(1.0, math.sqrt(max(R2r, 0.0)))); fp = math.acos(min(1.0, math.sqrt(max(R2p, 0.0))))
    return dict(R2r=float(R2r), R2p=float(R2p), corrL=float(cL), rhoE=float(rho), A=float(A), B=float(B),
                corr=float(corr), kappa=float(1 - abs(corr)), kmin=float(1 - math.cos(fr - fp)), gap=float(R2r - R2p), n=n)

def boot(y_x, y_z, X, B=200, seed=11):
    n = len(y_x); rng = np.random.default_rng(seed); acc = []
    for _ in range(B):
        idx = rng.integers(0, n, n); acc.append(decompose(y_x[idx], y_z[idx], X[idx]))
    keys = ['R2r', 'R2p', 'rhoE', 'kappa', 'kmin', 'A', 'B', 'corrL', 'gap']
    return {k + '_se': float(np.std([a[k] for a in acc])) for k in keys}

def run(rows, label, sets, Bt=200):
    xs = np.array([math.log(max(r['Xr'], 1)) for r in rows]); zs = np.array([math.log(max(r['Xpf'], 1) / max(r['Xr'], 1)) for r in rows])
    out = []
    for name, cols in sets:
        X = X_of(rows, cols); d = decompose(xs, zs, X); d.update(boot(xs, zs, X, Bt)); d['set'] = name; d['p'] = len(cols); d['label'] = label
        out.append(d)
        print('%-4s %-12s p=%2d R2r=%.4f R2p=%.4f gap=%+.3f rhoE=%+.3f(%.3f) corrL=%+.3f kappa=%.4f kmin=%.4f |B|=%.4f'
              % (label, name, d['p'], d['R2r'], d['R2p'], d['gap'], d['rhoE'], d['rhoE_se'], d['corrL'], d['kappa'], d['kmin'], abs(d['B'])), flush=True)
    return out

def main():
    out = sys.argv[1] if len(sys.argv) > 1 else 'logs/r1699_emp.json'
    OUT = []
    sets = [('T3', ['T3']), ('MOMENT9', NINE), ('MOMENT9+lamn', NINE + ['lamn']),
            ('EMP', ['T3'] + EMPX), ('EMP+BF', ['T3'] + EMPX + ['BF']),
            ('ALL', NINE + EXTRA), ('T3+T4r', ['T3', 'T4r']), ('T3+T5c', ['T3', 'T5c']), ('T3+lnT6', ['T3', 'lnT6'])]
    for pat, lab in [('r1698_N30_s*.json', 'n30'), ('r1698_N15_s*.json', 'n15')]:
        rows = load(pat); print(lab, 'rows', len(rows), flush=True)
        if rows:
            OUT += run(rows, lab, sets, Bt=200 if lab == 'n30' else 120)
    json.dump(OUT, open(os.path.join(ROOT, out), 'w'), indent=1)
    print('WROTE', out, flush=True)

if __name__ == '__main__':
    main()
