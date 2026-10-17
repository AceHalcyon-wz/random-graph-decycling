# -*- coding: utf-8 -*-
"""R759+：精确 E0（ILP）vs CoreHD 的同图规模化对照（n=300/500/800，c=3）
目的：判定 u_inf - theta_RS = 0.006 是真算法缺口，还是 theta_RS 本身偏低。
输出：decycling_results/finiten/e0_vs_corehd_scaling.json（逐实例追加）"""
import os, sys, json, time
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "research", "finiten"))
from pf_relax_gap import er_graph, ilp_pf_decycling  # noqa
import importlib.util
sp = importlib.util.spec_from_file_location("oa", os.path.join(ROOT, "research", "finiten", "orient_anneal.py"))
oa = importlib.util.module_from_spec(sp); sp.loader.exec_module(oa)

OUT = os.path.join(ROOT, "decycling_results", "finiten", "e0_vs_corehd_scaling.json")


def core_of(n, ei, ej):
    a = np.ones(n, bool)
    while True:
        e = (a[ei] & a[ej])
        if not e.any():
            break
        d = np.bincount(ei[e], minlength=n) + np.bincount(ej[e], minlength=n)
        rm = a & (d <= 1)
        if not rm.any():
            break
        a &= ~rm
    e = (a[ei] & a[ej])
    return int(a.sum()), int(e.sum())


def main():
    ns = [int(x) for x in (sys.argv[1].split(",") if len(sys.argv) > 1 else ["300"])]
    seeds = [int(x) for x in (sys.argv[2].split(",") if len(sys.argv) > 2 else ["1"])]
    tlim = float(sys.argv[3]) if len(sys.argv) > 3 else 300.0
    rows = []
    if os.path.exists(OUT):
        try:
            rows = json.load(open(OUT))
        except Exception:
            rows = []
    for n in ns:
        for seed in seeds:
            t0 = time.time()
            rng = np.random.default_rng(seed)
            nn, edges = er_graph(n, 3.0, rng)
            E0 = ilp_pf_decycling(nn, edges, with_solution=False, time_limit=tlim)
            t1 = time.time()
            ei = np.array([e[0] for e in edges], dtype=np.int64)
            ej = np.array([e[1] for e in edges], dtype=np.int64)
            nc, mc = core_of(nn, ei, ej)
            alive, dele, deg = oa.corehd(nn, ei, ej)
            k = int(dele.sum())
            r = dict(n=n, seed=seed, n_core=nc, m_core=mc, E0=int(E0),
                     E0_core=round(int(E0) / max(nc, 1), 5),
                     corehd=k, corehd_core=round(k / max(nc, 1), 5),
                     gap_core=round((k - int(E0)) / max(nc, 1), 5),
                     t_ilp=round(t1 - t0, 1))
            rows.append(r)
            with open(OUT, "w") as f:
                json.dump(rows, f, indent=1)
            print(json.dumps(r), flush=True)


if __name__ == "__main__":
    main()
