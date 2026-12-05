r"""r1697_nine.py : R1644 analysis - NINE standard coordinates (R1641/R1642) vs statistical coherence.
x=log X_raw, z=log(X_pf/X_raw); decompose corr(x,z)=A+B; report R2r,R2p,rhoE,corrL,kappa,kmin,gap (+bootstrap SE).
usage: r1697_nine.py [outjson]
"""
import sys, os, json, glob, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
NINE = ['T3', 'C4', 'C5', 'N5', 'N6', 'BOW', 'C6', 'P6', 'TR6']

def load(pat):
    rows = []
    for p in sorted(glob.glob(os.path.join(ROOT, 'logs', pat))):
        d = json.load(open(p)); tag = os.path.basename(p)
        for r in d['rows']:
            r = dict(r); r['tag'] = tag; rows.append(r)
    return rows

def mat(rows, cols, extra=None):
    X = np.array([[float(r[c]) for c in cols] for r in rows], dtype=float)
    if extra:
        for e in extra:
            if isinstance(rows[0][e], list):
                v = np.array([[float(x) for x in r[e]] for r in rows])
            else:
                v = np.array([[float(r[e])] for r in rows])
            X = np.hstack([X, v])
    return X

def decompose(y_x, y_z, X):
    n = len(y_x); Xd = np.hstack([np.ones((n, 1)), X])
    bx, *_ = np.linalg.lstsq(Xd, y_x, rcond=None); bz, *_ = np.linalg.lstsq(Xd, y_z, rcond=None)
    fx = Xd @ bx; fz = Xd @ bz; ex = y_x - fx; ez = y_z - fz
    vx = np.var(y_x); vz = np.var(y_z)
    R2r = 1.0 - np.var(ex) / vx; R2p = 1.0 - np.var(ez) / vz
    cL = np.corrcoef(fx, fz)[0, 1] if (np.std(fx) > 1e-14 and np.std(fz) > 1e-14) else 0.0
    rho = np.corrcoef(ex, ez)[0, 1] if (np.std(ex) > 1e-14 and np.std(ez) > 1e-14) else 0.0
    A = math.sqrt(max(R2r, 0.0) * max(R2p, 0.0)) * cL
    B = math.sqrt(max(1 - R2r, 0.0) * max(1 - R2p, 0.0)) * rho
    corr = np.corrcoef(y_x, y_z)[0, 1]; kappa = 1.0 - abs(corr)
    fr = math.acos(min(1.0, math.sqrt(max(R2r, 0.0)))); fp = math.acos(min(1.0, math.sqrt(max(R2p, 0.0))))
    return dict(R2r=float(R2r), R2p=float(R2p), corrL=float(cL), rhoE=float(rho), A=float(A), B=float(B),
                corr=float(corr), kappa=float(kappa), kmin=float(1.0 - math.cos(fr - fp)), gap=float(R2r - R2p), n=n)

def boot(y_x, y_z, X, B=200, seed=7):
    n = len(y_x); rng = np.random.default_rng(seed); acc = []
    for _ in range(B):
        idx = rng.integers(0, n, n)
        acc.append(decompose(y_x[idx], y_z[idx], X[idx]))
    keys = ['R2r', 'R2p', 'rhoE', 'kappa', 'kmin', 'A', 'B', 'corrL', 'gap']
    return {k + '_se': float(np.std([a[k] for a in acc])) for k in keys}

def run(rows, label, sets, Bt=200):
    xs = np.array([math.log(max(r['Xr'], 1)) for r in rows]); zs = np.array([math.log(max(r['Xpf'], 1) / max(r['Xr'], 1)) for r in rows])
    out = []
    for name, cols, extra in sets:
        X = mat(rows, cols, extra); d = decompose(xs, zs, X); d.update(boot(xs, zs, X, Bt)); d['set'] = name; d['p'] = X.shape[1]; d['label'] = label
        out.append(d)
        print('%-4s %-11s p=%2d R2r=%.4f(%.4f) R2p=%.4f(%.4f) dR2=%+.3f rhoE=%+.3f(%.3f) corrL=%+.3f kappa=%.4f(%.4f) kmin=%.4f'
              % (label, name, d['p'], d['R2r'], d['R2r_se'], d['R2p'], d['R2p_se'], d['gap'], d['rhoE'], d['rhoE_se'], d['corrL'], d['kappa'], d['kappa_se'], d['kmin']), flush=True)
    return out

def main():
    out = sys.argv[1] if len(sys.argv) > 1 else 'logs/r1697_nine.json'
    OUT = []
    r30 = load('r1696_N30_s*.json'); print('n30 rows', len(r30), flush=True)
    OUT += run(r30, 'n30', [('T3', ['T3'], None), ('NINE', NINE, None), ('NINE+lamn', NINE, ['lamn'])], Bt=200)
    r15 = load('r1696_N15_s*.json'); print('n15 rows', len(r15), flush=True)
    OUT += run(r15, 'n15', [('T3', ['T3'], None), ('NINE', NINE, None), ('NINE+lamn', NINE, ['lamn']),
                            ('NINE+U5', NINE, ['U5']), ('NINE+U6', NINE, ['U6']), ('NINE+U5U6', NINE, ['U5', 'U6']),
                            ('U5only', ['T3'], ['U5'])], Bt=120)
    json.dump(OUT, open(os.path.join(ROOT, out), 'w'), indent=1)
    print('WROTE', out, flush=True)

if __name__ == '__main__':
    main()
