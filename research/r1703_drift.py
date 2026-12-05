r"""r1703_drift.py : R1645 - drift of the coherence basis and of the two-channel split across n
(n=15,27,30,33,39,42; same estimator, G=400 each). Reports per n: kappa, kmin, minimal-basis sets,
rhoE, |B|, R2r, R2p, and the two-channel split (v_r=Var(log X_raw), v_p=Var(log p), floor=(sqrt vr - sqrt vp)^2).
usage: r1703_drift.py [outjson]
"""
import sys, os, json, glob, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
NINE = ['T3', 'C4', 'C5', 'N5', 'N6', 'BOW', 'C6', 'P6', 'TR6']
SETS = {
 'T3': ['T3'],
 'alg3': ['T3', 'C4', 'lamn'],
 'alg4': ['T3', 'C4', 'lamn', 'lnT6'],
 'alg4b': ['T3', 'C4', 'T5c', 'lamn'],
 'NINE': NINE,
 'NINE+lamn': NINE + ['lamn'],
 'EMP5': ['T3', 'T4r', 'T5c', 'lnT6', 'lamn'],
}
ORDER = [(15, 'r1698_N15_s*.json'), (27, 'r1702_N27_s*.json'), (30, 'r1698_N30_s*.json'),
         (33, 'r1702_N33_s*.json'), (39, 'r1702_N39_s*.json'), (42, 'r1702_N42_s*.json')]

def load(pat):
    rows = []
    for p in sorted(glob.glob(os.path.join(ROOT, 'logs', pat))):
        d = json.load(open(p)); tag = os.path.basename(p)
        for r in d['rows']:
            r = dict(r); r['lnT6'] = math.log(1.0 + r['T6c']); r['tag'] = tag; rows.append(r)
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

def boot(rows, cols, B=200, seed=17):
    rng = np.random.default_rng(seed); n = len(rows); acc = []
    for _ in range(B):
        idx = rng.integers(0, n, n); sub = [rows[i] for i in idx]
        try: acc.append(dec(sub, cols))
        except Exception: pass
    keys = ['R2r', 'R2p', 'rhoE', 'kappa', 'absB', 'kmin']
    return {k + '_se': float(np.std([a[k] for a in acc])) for k in keys}

def split(rows):
    xs = np.array([math.log(max(r['Xr'], 1)) for r in rows]); zs = np.array([math.log(max(r['Xpf'], 1) / max(r['Xr'], 1)) for r in rows])
    vr = float(np.var(xs)); vp = float(np.var(zs))
    corr = float(np.corrcoef(xs, zs)[0, 1]); v = float(np.var(np.log(np.maximum([r['Xpf'] for r in rows], 1))))
    floor = (math.sqrt(max(vr, 0)) - math.sqrt(max(vp, 0))) ** 2
    return dict(n=len(rows), vr=vr, vp=vp, floor=floor, vlog=v, kappa=1 - abs(corr), corr=corr,
                ratio_vr_vp=(vr / vp if vp > 0 else float('nan')))

def main():
    out = sys.argv[1] if len(sys.argv) > 1 else 'logs/r1703_drift.json'
    OUT = {}
    for n, pat in ORDER:
        rows = load(pat)
        if not rows:
            print('n=%d  (no data yet)' % n, flush=True); continue
        res = {'G': len(rows), 'split': split(rows), 'sets': {}}
        for name, cols in SETS.items():
            d = dec(rows, cols); d.update(boot(rows, cols)); res['sets'][name] = d
        OUT['n%d' % n] = res
        sp = res['split']
        print('n=%2d G=%3d kappa=%.4f corr=%+.3f vr=%.4f vp=%.4f floor=%.4f vlog=%.4f' %
              (n, sp['n'], sp['kappa'], sp['corr'], sp['vr'], sp['vp'], sp['floor'], sp['vlog']), flush=True)
        for name in ['T3', 'alg3', 'alg4', 'alg4b', 'EMP5', 'NINE', 'NINE+lamn']:
            d = res['sets'][name]
            print('   %-10s p=%2d R2r=%.3f R2p=%.3f gap=%+.3f rhoE=%+.3f(%.3f) |B|=%.4f(%.4f) kmin=%.4f' %
                  (name, d['p'], d['R2r'], d['R2p'], d['gap'], d['rhoE'], d['rhoE_se'], d['absB'], d['absB_se'], d['kmin']), flush=True)
    json.dump(OUT, open(os.path.join(ROOT, out), 'w'), indent=1)
    print('WROTE', out, flush=True)

if __name__ == '__main__':
    main()
