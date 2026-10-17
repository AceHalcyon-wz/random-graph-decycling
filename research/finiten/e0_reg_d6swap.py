# -*- coding: utf-8 -*-
"""R791b（并行广度）：M2 d=6 正则图精确 ILP 规模化（swap 版采样器，D-20）

R773/R782/R785 的 e0_reg_scaling.py 用拒绝版配置模型，d=6 在 n≥80 抽样失败。
本驱动改用 sample_regular_edges_swap（circulant + 双边交换 MCMC，均匀性已验证），
对 d=6、n=100/120 算精确 E₀（成对因子 ILP）与 φ（MTZ ILP）：
  ① 检验统一猜想 E₀/n → θ_RS(6) = 0.42360（对照 b(6) = 0.42262）；
  ② 检验 conj:pfsmallgap（φ − E₀ = O(1)）。
逐实例落盘、断点续跑、try/except 单点包裹（D-52）。

用法: python research/finiten/e0_reg_d6swap.py [d] [ns 逗号分隔] [seed] [tlim] [tag]
落盘: decycling_results/finiten/e0_reg_<tag>.json
"""
import sys
import json
import time
import traceback
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.graphthy.graphs import sample_regular_edges_swap  # noqa: E402
from research.finiten.pf_relax_gap import (  # noqa: E402
    ilp_pf_decycling, ilp_forest_fvs)


def out_path(tag):
    p = Path(str(ROOT), 'decycling_results', 'finiten', f'e0_reg_{tag}.json').resolve()
    allowed = Path(str(ROOT), 'decycling_results', 'finiten').resolve()
    if allowed not in p.parents:
        raise ValueError(f'result path outside allowed dir: {p}')
    return p


def main():
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    ns = [int(x) for x in (sys.argv[2].split(',') if len(sys.argv) > 2 else ['100'])]
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    tlim = float(sys.argv[4]) if len(sys.argv) > 4 else 420.0
    tag = sys.argv[5] if len(sys.argv) > 5 else f'd{d}swap_s{seed}'
    p = out_path(tag)
    rows = []
    if p.exists():
        try:
            rows = json.loads(p.read_text(encoding='utf-8'))
        except Exception:
            rows = []
    done = {(r.get('d'), r.get('n'), r.get('seed')) for r in rows if r.get('status') == 'ok'}
    for n in ns:
        if (d, n, seed) in done:
            print(f'skip d={d} n={n} seed={seed} (done)', flush=True)
            continue
        rng = np.random.default_rng(7910 * d + seed)
        try:
            uu, vv = sample_regular_edges_swap(n, d, rng)
            nn = n
            edges = [(int(a), int(b)) for a, b in zip(uu.tolist(), vv.tolist())]
        except Exception as e:
            print(f'sample fail d={d} n={n} seed={seed}: {e}', flush=True)
            continue
        t0 = time.time()
        try:
            E0 = ilp_pf_decycling(nn, edges, with_solution=False, time_limit=tlim)
            t1 = time.time()
            try:
                phi = ilp_forest_fvs(nn, edges, time_limit=min(tlim, 1200.0))
            except Exception:
                phi = None
            r = dict(kind='reg', d=d, n=int(nn), seed=seed, m=len(edges), E0=int(E0),
                     E0_n=round(int(E0) / int(nn), 5),
                     phi=(None if phi is None else int(phi)),
                     gap=(None if phi is None else int(phi) - int(E0)),
                     t_E0=round(t1 - t0, 1), sampler='swap', status='ok')
        except Exception as e:
            r = dict(kind='reg', d=d, n=int(nn), seed=seed, m=len(edges),
                     status='timeout', err=str(e)[:60],
                     t_E0=round(time.time() - t0, 1), sampler='swap')
        rows.append(r)
        p.write_text(json.dumps(rows, indent=1), encoding='utf-8')
        print(json.dumps(r), flush=True)


if __name__ == '__main__':
    try:
        main()
    except Exception:
        traceback.print_exc()
        sys.exit(1)
