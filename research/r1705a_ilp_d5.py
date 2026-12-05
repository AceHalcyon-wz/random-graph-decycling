# -*- coding: utf-8 -*-
"""R1705-A: d=5 正则图的**精确** E_0(G)（紧凑定向 ILP），给出 M2 d=5 窗口内的有限 n 精确点。

窗口（R1703-A）：[b(5), u_reg(5)] = [0.3785, 0.41105]；已有：贪婪 ~0.412（n=2000）、θ_RS(5)=0.378374。
本脚本用 research/finiten/pseudoforest_decycling.ilp_pseudoforest_decycling（定理级正确性：
伪森林 ⟺ 出度 <=1 定向）算 n<=150 的精确 E_0，看有限 n 趋势落在窗口何处。
"""
import json, sys, time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from decycling.graphthy.graphs import sample_regular_edges_swap, build_adj  # noqa: E402
from decycling.statphys.sa import greedy_fvs  # noqa: E402
from research.finiten.pseudoforest_decycling import ilp_pseudoforest_decycling  # noqa: E402

if __name__ == '__main__':
    d = 5
    ns = [int(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1 else ['30', '40', '50', '60', '80', '100'])]
    seeds = [int(x) for x in (sys.argv[2].split(',') if len(sys.argv) > 2 else ['1', '2'])]
    out = []
    for n in ns:
        for sd in seeds:
            rng = np.random.default_rng(4200 + 17 * n + sd)
            lo, hi = sample_regular_edges_swap(n, d, rng)
            edges = list(zip(lo.tolist(), hi.tolist()))
            adj = build_adj(n, lo, hi)
            t0 = time.time()
            e0 = ilp_pseudoforest_decycling(n, edges)
            t1 = time.time()
            g = len(greedy_fvs(adj, n))
            rec = dict(n=n, d=d, seed=sd, E0=int(e0), rho=e0 / n, greedy=g, g_ratio=g / n,
                       secs=t1 - t0)
            out.append(rec)
            print('n=%-3d sd=%d  E0=%-4d rho=%.5f | greedy=%-4d %.5f | %6.1fs' % (
                n, sd, e0, e0 / n, g, g / n, t1 - t0), flush=True)
    p = ROOT / 'logs' / 'r1705a_ilp_d5.json'
    old = []
    if p.exists():
        try:
            old = json.loads(p.read_text(encoding='utf-8'))
        except Exception:
            old = []
    p.write_text(json.dumps(old + out, indent=1), encoding='utf-8')
    print('saved', p, '(+%d records)' % len(out))
