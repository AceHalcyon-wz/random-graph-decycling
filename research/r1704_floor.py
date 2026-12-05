r"""r1704_floor.py : R1645 - the kappa-free floor of the two-channel split and the implied excess floor.
Per n: EX_raw, EX_pf, exc_raw, exc_pf, v_log, floor, ratio exc_pf/v_log, implied exc_min, identity residual.
usage: r1704_floor.py [outjson]
"""
import sys, os, json, glob, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
ORDER = [(15, 'r1698_N15_s*.json'), (27, 'r1702_N27_s*.json'), (30, 'r1698_N30_s*.json'),
         (33, 'r1702_N33_s*.json'), (39, 'r1702_N39_s*.json'), (42, 'r1702_N42_s*.json')]

def load(pat):
    rows = []
    for p in sorted(glob.glob(os.path.join(ROOT, 'logs', pat))):
        d = json.load(open(p))
        rows += d['rows']
    return rows

def stats(rows):
    Xr = np.array([max(r['Xr'], 0.0) for r in rows]); Xpf = np.array([max(r['Xpf'], 0.0) for r in rows])
    xs = np.log(np.maximum(Xr, 1.0)); zs = np.log(np.maximum(Xpf, 1.0)) - xs
    vr = float(np.var(xs)); vp = float(np.var(zs)); vlog = float(np.var(xs + zs))
    corr = float(np.corrcoef(xs, zs)[0, 1]); kappa = 1 - abs(corr)
    floor = (math.sqrt(vr) - math.sqrt(vp)) ** 2
    resid = vlog - (floor + 2 * math.sqrt(vr * vp) * kappa)
    expr = float(np.var(Xr) / max(np.mean(Xr) ** 2, 1e-300)); expf = float(np.var(Xpf) / max(np.mean(Xpf) ** 2, 1e-300))
    return dict(G=len(rows), EXr=float(np.mean(Xr)), EXpf=float(np.mean(Xpf)), expr=expr, expf=expf,
                vr=vr, vp=vp, vlog=vlog, floor=floor, kappa=kappa, corr=corr, resid=resid,
                ratio=expf / vlog if vlog > 0 else float('nan'), excmin=expf / vlog * floor if vlog > 0 else float('nan'),
                sqrt_rv=math.sqrt(vr * vp), twoterm=2 * math.sqrt(vr * vp) * kappa)

def boot(rows, key, B=200, seed=23):
    rng = np.random.default_rng(seed); n = len(rows); acc = []
    for _ in range(B):
        idx = rng.integers(0, n, n)
        try: acc.append(stats([rows[i] for i in idx])[key])
        except Exception: pass
    return float(np.std(acc))

def main():
    out = sys.argv[1] if len(sys.argv) > 1 else 'logs/r1704_floor.json'
    OUT = {}
    print('%-4s %5s %8s %9s %8s %8s %8s %8s %8s %8s %8s %8s' % ('n', 'G', 'EX_raw', 'EX_pf', 'exc_raw', 'exc_pf', 'vlog', 'floor', 'ratio', 'exc_min', 'kappa', 'resid'))
    for n, pat in ORDER:
        rows = load(pat)
        if not rows: continue
        st = stats(rows)
        st['floor_se'] = boot(rows, 'floor'); st['expf_se'] = boot(rows, 'expf'); st['ratio_se'] = boot(rows, 'ratio')
        st['kappa_se'] = boot(rows, 'kappa')
        OUT['n%d' % n] = st
        print('%-4d %5d %8.1f %9.1f %8.4f %8.4f %8.4f %8.4f %8.3f %8.4f %8.4f %+.2e'
              % (n, st['G'], st['EXr'], st['EXpf'], st['expr'], st['expf'], st['vlog'], st['floor'], st['ratio'], st['excmin'], st['kappa'], st['resid']), flush=True)
    # constant-floor test over n>=27
    ns = [k for k in OUT if int(k[1:]) >= 27]
    fl = [OUT[k]['floor'] for k in ns]; sg = [OUT[k]['floor_se'] for k in ns]
    w = np.array([1 / s ** 2 for s in sg]); f = np.array(fl)
    wm = float(np.sum(w * f) / np.sum(w)); wchi = float(np.sum(w * (f - wm) ** 2)); dof = len(f) - 1
    OUT['floor_const'] = dict(ns=[int(k[1:]) for k in ns], wmean=wm, chi2=wchi, dof=dof)
    print('floor over n>=27: weighted mean %.4f  chi2=%.2f/%d  (scatter sd %.4f, mean se %.4f)' % (wm, wchi, dof, float(np.std(f)), float(np.mean(sg))), flush=True)
    # exc_min implied
    em = [OUT[k]['excmin'] for k in ns]
    print('implied exc_min over n>=27: %.4f +- %.4f (min %.4f max %.4f)' % (float(np.mean(em)), float(np.std(em)), min(em), max(em)), flush=True)
    OUT['excmin_summary'] = dict(mean=float(np.mean(em)), sd=float(np.std(em)), lo=min(em), hi=max(em))
    json.dump(OUT, open(os.path.join(ROOT, out), 'w'), indent=1)
    print('WROTE', out, flush=True)

if __name__ == '__main__':
    main()
