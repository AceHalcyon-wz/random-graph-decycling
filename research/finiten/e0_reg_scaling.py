# -*- coding: utf-8 -*-
"""R772：随机 d-正则图（d=5/6）精确 E0 的规模化 ILP 检验
目的：① 检验统一猜想 E0/n → theta_RS(d)（d=5: 0.37838；d=6: 0.42360）；
      ② 检验 conj:pfsmallgap（phi - E0 = O(1)）在 M2 系综；
      ③ 与下界 b(d)（R406/R433 修正表）对照。
逐实例落盘 + try/except 单点包裹（D-52）。
"""
import os, sys, json, time
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'research', 'finiten'))
from pf_relax_gap import regular_graph, ilp_pf_decycling, ilp_forest_fvs  # noqa

OUT = os.path.join(ROOT, 'decycling_results', 'finiten', 'e0_reg_scaling.json')


def main():
    ds = [int(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1 else ['5'])]
    ns = [int(x) for x in (sys.argv[2].split(',') if len(sys.argv) > 2 else ['100'])]
    seeds = [int(x) for x in (sys.argv[3].split(',') if len(sys.argv) > 3 else ['1'])]
    tlim = float(sys.argv[4]) if len(sys.argv) > 4 else 150.0
    rows = []
    if os.path.exists(OUT):
        try:
            rows = json.load(open(OUT))
        except Exception:
            rows = []
    for d in ds:
        for n in ns:
            for seed in seeds:
                rng = np.random.default_rng(1000 * d + seed)
                try:
                    nn, edges = regular_graph(n, d, rng)
                except Exception as e:
                    print('sample fail', d, n, seed, e, flush=True); continue
                t0 = time.time()
                try:
                    E0 = ilp_pf_decycling(nn, edges, with_solution=False, time_limit=tlim)
                    t1 = time.time()
                    try:
                        phi = ilp_forest_fvs(nn, edges, time_limit=tlim)
                    except Exception:
                        phi = None
                    r = dict(kind='reg', d=d, n=nn, seed=seed, m=len(edges), E0=int(E0),
                             E0_n=round(int(E0) / nn, 5), phi=(None if phi is None else int(phi)),
                             gap=(None if phi is None else int(phi) - int(E0)),
                             t_E0=round(t1 - t0, 1), status='ok')
                except Exception as e:
                    r = dict(kind='reg', d=d, n=nn, seed=seed, m=len(edges), status='timeout',
                             err=str(e)[:60], t_E0=round(time.time() - t0, 1))
                rows.append(r)
                with open(OUT, 'w') as f:
                    json.dump(rows, f, indent=1)
                print(json.dumps(r), flush=True)


if __name__ == '__main__':
    main()
