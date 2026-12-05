# -*- coding: utf-8 -*-
"""R1704-A: d=5 正则图上 E_0/n 的构造型上界（贪心 + 硬约束 SA 证书）。

背景：R1703-A 判 b(5)=0.3785–0.3786 为下界，§1.4 的流体上界 u_reg(5)=0.41105，
窗口宽 8.6%。本脚本用 decycling 既有机器（greedy_fvs + sa_fvs + 独立 verify_fvs）
给出更小的构造型证书 |S|/n，从而收窄 M2 d=5 的窗口。
注意：森林删除集自动是伪森林删除集，故 |S|/n 是 E_0/n 的合法上界。
"""
import json, sys, time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from decycling.graphthy.graphs import sample_regular_edges, build_adj  # noqa: E402
from decycling.statphys.sa import greedy_fvs, sa_fvs, verify_fvs        # noqa: E402

if __name__ == '__main__':
    d = 5
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    seeds = [int(x) for x in (sys.argv[2].split(',') if len(sys.argv) > 2 else ['1', '2'])]
    sweeps = int(sys.argv[3]) if len(sys.argv) > 3 else 300
    out = []
    for sd in seeds:
        rng = np.random.default_rng(1000 + sd)
        t0 = time.time()
        ei, ej = sample_regular_edges(n, d, rng)
        adj = build_adj(n, ei, ej)
        t1 = time.time()
        S0 = greedy_fvs(adj, n)
        ok0 = verify_fvs(adj, n, S0)
        t2 = time.time()
        S = sa_fvs(adj, n, S0, seed=sd, sweeps=sweeps, T0=1.5, T1=0.02, rebuild_every=15)
        ok1 = verify_fvs(adj, n, S)
        t3 = time.time()
        rec = dict(n=n, d=d, seed=sd, greedy=len(S0), sa=len(S), g_ratio=len(S0) / n,
                   s_ratio=len(S) / n, ok_greedy=bool(ok0), ok_sa=bool(ok1),
                   t_sample=t1 - t0, t_greedy=t2 - t1, t_sa=t3 - t2, sweeps=sweeps)
        out.append(rec)
        print('n=%d seed=%d greedy=%d (%.4f)  SA=%d (%.4f)  verify=%s/%s  t=%.1f/%.1f/%.1fs' % (
            n, sd, len(S0), len(S0) / n, len(S), len(S) / n, ok0, ok1, t1 - t0, t2 - t1, t3 - t2),
            flush=True)
    p = ROOT / 'logs' / ('r1704a_d5_n%d.json' % n)
    p.write_text(json.dumps(out, indent=1), encoding='utf-8')
    print('saved', p)
