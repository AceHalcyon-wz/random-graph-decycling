r"""r1700_dom.py : dominance analysis - which columns carry the residual coherence?
Base T3; incremental chains; single-column increments; also the exact rank-3/5 algebraic ladders.
usage: r1700_dom.py [outjson]
"""
import sys, os, json, glob, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
NINE = ['T3', 'C4', 'C5', 'N5', 'N6', 'BOW', 'C6', 'P6', 'TR6']
CAND = ['T3', 'C4', 'C5', 'N5', 'N6', 'BOW', 'C6', 'P6', 'TR6', 'T4r', 'T5c', 'lnT6', 'BF', 'lam2', 'lamn']

def load(pat):
    rows = []
    for p in sorted(glob.glob(os.path.join(ROOT, 'logs', pat))):
        d = json.load(open(p))
        for r in d['rows']:
            r = dict(r); r['lnT6'] = math.log(1.0 + r['T6c']); rows.append(r)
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
    A = math.sqrt(max(R2r, 0) * max(R2p, 0)) * cL
    B = math.sqrt(max(1 - R2r, 0) * max(1 - R2p, 0)) * rho
    corr = np.corrcoef(xs, zs)[0, 1]
    fr = math.acos(min(1.0, math.sqrt(max(R2r, 0)))); fp = math.acos(min(1.0, math.sqrt(max(R2p, 0))))
    return dict(p=len(cols), R2r=float(R2r), R2p=float(R2p), rhoE=float(rho), corrL=float(cL), A=float(A), B=float(B),
                kappa=float(1 - abs(corr)), kmin=float(1 - math.cos(fr - fp)), gap=float(R2r - R2p),
                absB=float(abs(B)), cols=list(cols))

def main():
    out = sys.argv[1] if len(sys.argv) > 1 else 'logs/r1700_dom.json'
    OUT = {}
    for pat, lab in [('r1698_N30_s*.json', 'n30'), ('r1698_N15_s*.json', 'n15')]:
        rows = load(pat)
        if not rows: continue
        res = {'n': len(rows), 'cand': {}, 'chains': {}, 'single': {}}
        for c in CAND:
            res['cand'][c] = dec(rows, ['T3', c]) if c != 'T3' else dec(rows, ['T3'])
        # incremental chains
        chains = {
            'T3': ['T3'],
            'T3+lnT6': ['T3', 'lnT6'],
            'T3+lnT6+lamn': ['T3', 'lnT6', 'lamn'],
            'T3+lnT6+lamn+T5c': ['T3', 'lnT6', 'lamn', 'T5c'],
            'T3+lnT6+lamn+T5c+T4r': ['T3', 'lnT6', 'lamn', 'T5c', 'T4r'],
            'MOMENT9': NINE,
            'MOMENT9+lamn': NINE + ['lamn'],
            'MOMENT9+lag': NINE + ['lnT6', 'lamn'],
            'algebra_j4': ['T3', 'C4'],
            'algebra_j4+lamn': ['T3', 'C4', 'lamn'],
            'algebra_j4+T4r': ['T3', 'C4', 'T4r'],
        }
        for k, v in chains.items(): res['chains'][k] = dec(rows, v)
        # single increments from base {T3} -> {T3, lamn} to see marginal effect of each of the rest
        for c in CAND:
            if c == 'T3': continue
            res['single'][c] = dec(rows, ['T3', 'lamn', c])
        OUT[lab] = res
        print('==', lab, 'G=%d' % len(rows), flush=True)
        for k, v in res['chains'].items():
            print('  %-24s p=%2d R2r=%.4f R2p=%.4f gap=%+.3f rhoE=%+.3f |B|=%.4f kmin=%.4f' % (k, v['p'], v['R2r'], v['R2p'], v['gap'], v['rhoE'], v['absB'], v['kmin']), flush=True)
        print('  -- marginal on top of {T3,lamn}:', flush=True)
        for k, v in sorted(res['single'].items(), key=lambda kv: kv[1]['rhoE']):
            print('     +%-6s p=%2d dR2r=%+.3f dR2p=%+.3f rhoE=%+.3f |B|=%.4f' % (k, v['p'], v['R2r'] - res['single']['X'] if False else v['R2r'], v['R2p'], v['rhoE'], v['absB']), flush=True)
    json.dump(OUT, open(os.path.join(ROOT, out), 'w'), indent=1)
    print('WROTE', out, flush=True)

if __name__ == '__main__':
    main()
