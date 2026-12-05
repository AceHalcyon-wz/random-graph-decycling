# -*- coding: utf-8 -*-
"""R1705-A/B: 随机 d-正则图上 E_0(G) 的**精确** ILP 扫描（d=3..7, n<=80）。

用途：M2 侧的有限 n 精确基线。d=3,4 有已证精确值（1/4, 1/3）作校准；
d>=5 的精确值此前未算过，而 R1703-A 只给出窗口 [0.3785, 0.41105]。
ILP：min |S| s.t. G-S 有出度<=1 定向（伪森林的 Hakimi 等价），见
research/finiten/pseudoforest_decycling.ilp_pseudoforest_decycling。
"""
import json, sys, time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from decycling.graphthy.graphs import sample_regular_edges_swap  # noqa: E402
from research.finiten.pseudoforest_decycling import ilp_pseudoforest_decycling  # noqa: E402

if __name__ == '__main__':
    ds = [int(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1 else ['3', '4', '5'])]
    ns = [int(x) for x in (sys.argv[2].split(',') if len(sys.argv) > 2 else ['20', '30', '40'])]
    seeds = [int(x) for x in (sys.argv[3].split(',') if len(sys.argv) > 3 else ['1'])]
    out = []
    for d in ds:
        for n in ns:
            if (n * d) % 2:
                continue
            for sd in seeds:
                rng = np.random.default_rng(5000 + 31 * d + 7 * n + sd)
                lo, hi = sample_regular_edges_swap(n, d, rng)
                edges = list(zip(lo.tolist(), hi.tolist()))
                t0 = time.time()
                e0 = ilp_pseudoforest_decycling(n, edges)
                dt = time.time() - t0
                rec = dict(d=d, n=n, seed=sd, E0=int(e0), rho=e0 / n, secs=dt)
                out.append(rec)
                print('d=%d n=%-3d sd=%d  E0=%-4d rho=%.5f  [%5.1fs]' % (d, n, sd, e0, e0 / n, dt),
                      flush=True)
    p = ROOT / 'logs' / 'r1705_reg_ilp.json'
    old = []
    if p.exists():
        try:
            old = json.loads(p.read_text(encoding='utf-8'))
        except Exception:
            old = []
    p.write_text(json.dumps(old + out, indent=1), encoding='utf-8')
    print('saved', p, '(+%d)' % len(out))
