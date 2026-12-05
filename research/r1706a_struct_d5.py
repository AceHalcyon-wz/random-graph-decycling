# -*- coding: utf-8 -*-
"""R1706-A: ILP 最优解的结构解剖（d=5 正则图）——为什么度数贪心差 7%。

输出：|S|、e(S)、S 的内部平均度、G-S 的分量谱（树/单环）、G-S 的平均度、
以及 S 与 greedy 解的结构对照。证书经独立伪森林判据验证。
"""
import sys, json, time
from collections import Counter, deque
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from decycling.graphthy.graphs import sample_regular_edges  # noqa: E402
from decycling.statphys.sa import greedy_fvs  # noqa: E402


def build(n, edges):
    edges = [tuple(sorted(e)) for e in edges]
    edges = list(dict.fromkeys(edges))
    m = len(edges)
    neigh = [[] for _ in range(n)]
    for ei, (u, v) in enumerate(edges):
        neigh[u].append((ei, v))
        neigh[v].append((ei, u))
    nvar = n + 2 * m

    def xidx(u, v, ei):
        a, b = edges[ei]
        return n + 2 * ei if (u == a and v == b) else n + 2 * ei + 1

    rows, lb, ub = [], [], []
    for u in range(n):
        rows.append([(xidx(u, v, ei), 1.0) for ei, v in neigh[u]])
        lb.append(-np.inf); ub.append(1.0)
    for ei, (u, v) in enumerate(edges):
        rows.append([(xidx(u, v, ei), 1.0), (xidx(v, u, ei), 1.0)])
        lb.append(-np.inf); ub.append(1.0)
    for ei, (u, v) in enumerate(edges):
        rows.append([(xidx(u, v, ei), -1.0), (xidx(v, u, ei), -1.0), (u, -1.0), (v, -1.0)])
        lb.append(-np.inf); ub.append(-1.0)
    for ei, (u, v) in enumerate(edges):
        rows.append([(xidx(u, v, ei), 1.0), (u, 1.0)])
        lb.append(-np.inf); ub.append(1.0)
        rows.append([(xidx(v, u, ei), 1.0), (v, 1.0)])
        lb.append(-np.inf); ub.append(1.0)
    rr, cc, vv = [], [], []
    for ri, row in enumerate(rows):
        for col, val in row:
            rr.append(ri); cc.append(col); vv.append(val)
    A = coo_matrix((vv, (rr, cc)), shape=(len(rows), nvar)).tocsr()
    c = np.zeros(nvar); c[:n] = 1.0
    return A, np.array(lb), np.array(ub), c, nvar, edges


def comps_stats(n, edges, S):
    """G-S 的分量谱：返回 (树分量数, 单环分量数, 顶点数, 边数, 最大分量, 平均度)。"""
    Sset = set(int(v) for v in S)
    adj = [[] for _ in range(n)]
    for u, v in edges:
        if u not in Sset and v not in Sset:
            adj[u].append(v); adj[v].append(u)
    seen = [False] * n
    trees = uni = 0
    vtot = etot = 0
    biggest = 0
    for s in range(n):
        if s in Sset or seen[s]:
            continue
        st = [s]; seen[s] = True
        vv = ee = 0
        while st:
            x = st.pop(); vv += 1
            for y in adj[x]:
                ee += 1
                if not seen[y]:
                    seen[y] = True; st.append(y)
        ee //= 2
        vtot += vv; etot += ee
        biggest = max(biggest, vv)
        if ee == vv - 1:
            trees += 1
        elif ee == vv:
            uni += 1
        else:
            raise RuntimeError('not a pseudoforest: e=%d v=%d' % (ee, vv))
    return dict(trees=trees, unicyclic=uni, v=vtot, e=etot, biggest=biggest,
                avg_deg=(2.0 * etot / vtot if vtot else 0.0))


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 80
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rng = np.random.default_rng(9100 + 13 * n + sd)
    lo, hi = sample_regular_edges(n, 5, rng)
    edges = list(zip(lo.tolist(), hi.tolist()))
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v); adj[v].append(u)
    A, lb, ub, c, nvar, E = build(n, edges)
    t0 = time.time()
    res = milp(c, integrality=np.ones(nvar), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, lb, ub), options={"time_limit": 600.0, "mip_rel_gap": 0.0})
    x = np.round(res.x[:n]).astype(int)
    S = [i for i in range(n) if x[i] == 1]
    st = comps_stats(n, E, S)
    # internal edges of S
    Sset = set(S)
    eS = sum(1 for u, v in E if u in Sset and v in Sset)
    degS = Counter(sum(1 for w in adj[u] if w in Sset) for u in S)
    G = greedy_fvs(adj, n)
    stG = comps_stats(n, E, G)
    eG = sum(1 for u, v in E if u in set(G) and v in set(G))
    out = dict(n=n, seed=sd, E0=len(S), rho=len(S) / n, eS=eS, avg_deg_S=2.0 * eS / len(S),
               degS_hist=dict(sorted(degS.items())), **st,
               greedy=len(G), g_rho=len(G) / n, g_eS=eG, g_avg_deg_S=2.0 * eG / len(G),
               g_stats=stG, secs=time.time() - t0, status=int(res.status))
    print(json.dumps(out, indent=1, ensure_ascii=False))
    p = ROOT / 'logs' / ('r1706a_struct_n%d_s%d.json' % (n, sd))
    p.write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding='utf-8')
    print('saved', p)
