r"""r1701_final.py : R1644 final tables - bootstrap SEs for the decisive coordinate sets, half-sample stability,
and the n15/n30 basis-dependence comparison.
usage: r1701_final.py [outjson]
"""
import sys, os, json, glob, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
NINE = ['T3', 'C4', 'C5', 'N5', 'N6', 'BOW', 'C6', 'P6', 'TR6']

def load(pat):
    rows = []
    for p in sorted(glob.glob(os.path.join(ROOT, 'logs', pat))):
        d = json.load(open(p))
        for r in d['rows']:
            r = dict(r); r['lnT6'] = math.log(1.0 + r['T6c']); r['tag'] = os.path.basename(p); rows.append(r)
    return rows

def dec(rows, cols):
    xs = np.array([math.log(max(r['Xr'], 1)) for r in rows]); zs = np.array([math.log(max(r['Xpf'], 1) / max(r['Xr'], 1)) for r in rows])
    X = np.array([[float(r[c]) for c in cols] for r in rows]); n = len(xs)
    Xd = np.hstack([np.ones((n, 1)), X])
    bx, *_ = np.linalg.lstsq(Xd, xs, rcond=None); bz, *_ = np.linalg.lstsq(Xd, zs, rcond=None)
    fx = Xd @ bx; fz = Xd @ bz; ex = xs - fx; ez = zs - fz
    R2r = 1 - np.var(ex) / np.var(xs); R2p = 1 - np.var(ez) / np.var(zs)
    rho = np.corrcoef(ex, ez)[0, 1] if (np.std(ex) > 1e-14 and np.std(ez) > 1e-14) else 0.0
    cL = np.corrcoef(fx, fz)[0, 1] if (np.std(fx) > 1e-14 and np.std(fz) > 1e-14) else 0.0
    A = math.sqrt(max(R2r, 0) * max(R2p, 0)) * cL; B = math.sqrt(max(1 - R2r, 0) * max(1 - R2p, 0)) * rho
    corr = np.corrcoef(xs, zs)[0, 1]
    fr = math.acos(min(1.0, math.sqrt(max(R2r, 0)))); fp = math.acos(min(1.0, math.sqrt(max(R2p, 0))))
    return dict(p=len(cols), R2r=float(R2r), R2p=float(R2p), rhoE=float(rho), corrL=float(cL), A=float(A), B=float(B),
                kappa=float(1 - abs(corr)), kmin=float(1 - math.cos(fr - fp)), gap=float(R2r - R2p), absB=float(abs(B)))

def boot(rows, cols, B=300, seed=13):
    rng = np.random.default_rng(seed); n = len(rows); acc = []
    for _ in range(B):
        idx = rng.integers(0, n, n)
        sub = [rows[i] for i in idx]
        try: acc.append(dec(sub, cols))
        except Exception: pass
    keys = ['R2r', 'R2p', 'rhoE', 'kappa', 'kmin', 'absB', 'gap']
    return {k + '_se': float(np.std([a[k] for a in acc])) for k in keys}

SETS = {
 'T3': ['T3'],
 'algn3(=T3,C4,lamn)': ['T3', 'C4', 'lamn'],
 'algn4(=T3,C4,lamn,lnT6)': ['T3', 'C4', 'lamn', 'lnT6'],
 'algn4b(=T3,C4,T5c,lamn)': ['T3', 'C4', 'T5c', 'lamn'],
 'MOMENT9': NINE,
 'MOMENT9+lamn': NINE + ['lamn'],
 'MOMENT9+lag': NINE + ['lnT6', 'lamn'],
 'EMP5': ['T3', 'T4r', 'T5c', 'lnT6', 'lamn'],
 'ALL15': NINE + ['T4r', 'T5c', 'lnT6', 'BF', 'lam2', 'lamn'],
}

def main():
    out = sys.argv[1] if len(sys.argv) > 1 else 'logs/r1701_final.json'
    OUT = {}
    for pat, lab in [('r1698_N30_s*.json', 'n30'), ('r1698_N15_s*.json', 'n15')]:
        rows = load(pat)
        if not rows: continue
        res = {'n': len(rows), 'rows': {}}
        for name, cols in SETS.items():
            d = dec(rows, cols); d.update(boot(rows, cols, 300)); res['rows'][name] = d
            print('%-4s %-24s p=%2d R2r=%.4f R2p=%.4f gap=%+.3f rhoE=%+.3f(%.3f) |B|=%.4f(%.4f) kmin=%.4f'
                  % (lab, name, d['p'], d['R2r'], d['R2p'], d['gap'], d['rhoE'], d['rhoE_se'], d['absB'], d['absB_se'], d['kmin']), flush=True)
        # half-sample stability (files s0-s3 vs s4-s7)
        tags = sorted(set(r['tag'] for r in rows))
        h1 = [r for r in rows if r['tag'] in tags[:len(tags)//2]]; h2 = [r for r in rows if r['tag'] in tags[len(tags)//2:]]
        res['halves'] = {}
        print('  -- half-sample split (%s vs %s), G=%d/%d' % (tags[0] if tags else '', tags[len(tags)//2] if len(tags) > len(tags)//2 else '', len(h1), len(h2)), flush=True)
        for name in ['algn3(=T3,C4,lamn)', 'MOMENT9+lamn', 'EMP5']:
            cols = SETS[name]
            d1 = dec(h1, cols); d2 = dec(h2, cols)
            res['halves'][name] = {'h1': d1, 'h2': d2}
            print('     %-24s rhoE=%+.3f / %+.3f   |B|=%.4f / %.4f   R2r=%.3f / %.3f R2p=%.3f / %.3f'
                  % (name, d1['rhoE'], d2['rhoE'], d1['absB'], d2['absB'], d1['R2r'], d2['R2r'], d1['R2p'], d2['R2p']), flush=True)
        OUT[lab] = res
    json.dump(OUT, open(os.path.join(ROOT, out), 'w'), indent=1)
    print('WROTE', out, flush=True)

if __name__ == '__main__':
    main()
