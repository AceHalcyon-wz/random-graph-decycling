# -*- coding: utf-8 -*-
"""R1703-B: b_pf(5) 的高 K 值（伪森林阈值），用于核对 R1703-A 的森林/伪森林差。"""
import json, sys, time
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research.bounds.forest_vs_pf_threshold import alpha1, fit_inf  # noqa: E402

if __name__ == '__main__':
    d = 5
    Ks = [400, 900, 1800]
    vals = []
    for K in Ks:
        t0 = time.time()
        a, _ = alpha1(d, K, False)
        vals.append(1 - a)
        print('d=%d K=%d: b_pf=%.7f  [%.0fs]' % (d, K, 1 - a, time.time() - t0), flush=True)
    fit = fit_inf(Ks, vals)
    print('fit b_pf(inf): A=%.7f (res %.1e)  B=%.7f' % (fit['modelA'], fit['residA'], fit['modelB']))
    out = ROOT / 'logs' / 'r1703b_b5pf.json'
    Path(out).write_text(json.dumps(dict(d=d, Ks=Ks, b_pf=vals, fit=fit), indent=1), encoding='utf-8')
    print('saved', out)
