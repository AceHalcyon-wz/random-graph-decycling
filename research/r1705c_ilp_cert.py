# -*- coding: utf-8 -*-
"""R1705-C: d=5 大 n 的 ILP **证书**（不要求最优性证明）：time_limit 放宽到 1800s，
返回 incumbent（可验证的合法删除集 => E_0 的上界）与 LP* 下界，构成逐图夹逼。
"""
import sys, json, time
from pathlib import Path
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from decycling.graphthy.graphs import sample_regular_edges
from research.r1706a_struct_d5 import build, comps_stats

if __name__ == '__main__':
    d = 5
    for n in [int(x) for x in sys.argv[1].split(',')]:
        for sd in [int(x) for x in sys.argv[2].split(',')]:
            rng = np.random.default_rng(9100 + 13 * n + sd)
            lo, hi = sample_regular_edges(n, d, rng)
            edges = list(zip(lo.tolist(), hi.tolist()))
            A, lb, ub, c, nvar, E = build(n, edges)
            t0 = time.time()
            resL = milp(c, integrality=np.zeros(nvar), bounds=Bounds(0, 1),
                        constraints=LinearConstraint(A, lb, ub), options={"time_limit": 600.0})
            res = milp(c, integrality=np.ones(nvar), bounds=Bounds(0, 1),
                       constraints=LinearConstraint(A, lb, ub),
                       options={"time_limit": 1800.0, "mip_rel_gap": 0.0})
            x = np.round(res.x[:n]).astype(int) if res.x is not None else None
            S = [i for i in range(n) if x is not None and x[i] == 1]
            ok = False
            if S:
                try:
                    st = comps_stats(n, E, S); ok = True
                except Exception:
                    ok = False
            rec = dict(n=n, seed=sd, lp=float(resL.fun), incumbent=len(S), ratio=len(S) / n,
                       feasible=ok, status=int(res.status), secs=time.time() - t0)
            print('n=%d sd=%d LP*=%.2f  incumbent=%d (%.5f) feasible=%s status=%d [%.0fs]' % (
                n, sd, rec['lp'], rec['incumbent'], rec['ratio'], ok, rec['status'], rec['secs']), flush=True)
            p = ROOT / 'logs' / ('r1705c_cert_n%d_s%d.json' % (n, sd))
            p.write_text(json.dumps(rec, indent=1), encoding='utf-8')
