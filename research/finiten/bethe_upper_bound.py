# -*- coding: utf-8 -*-
"""R131: Bethe 上界（零温 Shearer 熵界）的有限图验证。

核心判据（本轮纸面推导的验证目标）：
    min-sum 一致场的 Bethe 能量  θ_Bethe(G) = Σ_v f̂_v − Σ_e f̂_e
    应满足  θ_Bethe(G) ≤ E₀(G)（E₀ = 伪森林去环数精确值）。

若对所有含环小图成立 ⟹ 零温 Shearer 熵界方向正确 ⟹
    E₀(G)/n ≥ θ_RS（严格下界，不需负关联/无凝聚）
⟹ 闭合 P1a(c=3) 的下界缺口（0.12675 → 0.13480）。

背景（为何本轮重开此方向）：
    R91 关闭的"负关联"只影响下界方向（φ ≤ θ_RS 上界缺口），
    而上界方向（φ ≥ θ_RS 下界缺口）的 Shearer 熵界不需要负关联。
    Salez 框架的"上界部分"（Shearer 熵界 + 局部弱收敛）对顶点版
    （Zhou 模型 = pairwise 因子图）同样成立，R91 未排除。

min-sum 更新与能量公式：完全复用 `decycling.statphys.cavity` 的
    ms_update / fhat_vertex / fhat_edge 语义（标量有限图版）。
"""
import json
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.statphys.cavity import brute_force_Z_E0
from decycling.graphthy.graphs import sample_er_edges
from decycling.paths import out
from research.finiten.pseudoforest_multiplicity import optimal_deletion_set

__all__ = ["named_graphs", "loopy_minsum_bethe", "verify", "run"]


def named_graphs():
    """命名图邻接表（去环数经典测试例，与 R61/R65/R66 对齐）。"""
    def edges_to_adj(n, edges):
        adj = [[] for _ in range(n)]
        for u, v in edges:
            adj[u].append(v)
            adj[v].append(u)
        return adj
    return {
        "triangle": edges_to_adj(3, [(0, 1), (1, 2), (0, 2)]),
        "C4": edges_to_adj(4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
        "K4": edges_to_adj(4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
        "bowtie": edges_to_adj(5, [(0, 1), (1, 2), (0, 2), (0, 3), (3, 4), (0, 4)]),
        "theta_K23": edges_to_adj(5, [(0, 2), (0, 3), (0, 4),
                                      (1, 2), (1, 3), (1, 4)]),
        "two_triangles": edges_to_adj(6, [(0, 1), (1, 2), (0, 2),
                                          (3, 4), (4, 5), (3, 5)]),
        "C5": edges_to_adj(5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]),
        "C6_plus_chord": edges_to_adj(6, [(0, 1), (1, 2), (2, 3), (3, 4),
                                          (4, 5), (5, 0), (0, 3)]),
    }


def loopy_minsum_bethe(adj, seed=0, damp=0.5, iters=20000, tol=1e-12):
    """一般图（含环）上的 loopy min-sum，返回 (θ_Bethe, diff, niter)。

    多起点由调用方控制（seed 变化）。阻尼 damp ∈ [0,1) 为新值权重。
    能量公式与 `cavity.minsum_tree` 一致（顶点 f̂_i − 边 f̂_ij）。
    """
    n = len(adj)
    rng = np.random.default_rng(seed)
    msg = {}
    for i in range(n):
        for j in adj[i]:
            msg[(i, j)] = (rng.random(), rng.random() * 2.0)

    def update(i, j):
        ins = [k for k in adj[i] if k != j]
        if not ins:
            return (1.0, 0.0)
        m = np.array([min(msg[(k, i)][0], msg[(k, i)][1]) for k in ins])
        M = float(m.sum())
        cand = [m[t] for t, k in enumerate(ins) if msg[(k, i)][0] > 0.0]
        mstar = max(cand) if cand else 0.0
        W = min(1.0, M, M - mstar)
        return (1.0 - W, M - W)

    diff = np.inf
    niter = 0
    for it in range(iters):
        new = {key: update(*key) for key in msg}
        if damp > 0:
            for key in msg:
                new[key] = (damp * new[key][0] + (1 - damp) * msg[key][0],
                            damp * new[key][1] + (1 - damp) * msg[key][1])
        diff = 0.0
        for key in msg:
            diff = max(diff, abs(new[key][0] - msg[key][0]),
                       abs(new[key][1] - msg[key][1]))
        msg = new
        niter = it + 1
        if diff < tol:
            break

    # Bethe 能量
    E = 0.0
    for i in range(n):
        if not adj[i]:
            continue
        m = np.array([min(msg[(k, i)][0], msg[(k, i)][1]) for k in adj[i]])
        M = float(m.sum())
        cand = [m[t] for t, k in enumerate(adj[i]) if msg[(k, i)][0] > 0.0]
        mstar = max(cand) if cand else 0.0
        E += min(1.0, M, M - mstar)
    for i in range(n):
        for j in adj[i]:
            if i < j:
                gi, ri = msg[(i, j)]
                gj, rj = msg[(j, i)]
                mi, mj = min(gi, ri), min(gj, rj)
                terms = [gi + gj]
                if gi > 0:
                    terms.append(mj)
                if gj > 0:
                    terms.append(mi)
                E -= min(terms)
    return float(E), diff, niter


def _E0_ilp(n, adj):
    """用 R61-B 精确 ILP 算 E₀（对 n≤12 快，替代暴力枚举）。"""
    edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
    return optimal_deletion_set(n, edges)[0]


def verify(named=True, er=True, seeds=(0, 1, 2, 3), ns=(8, 9, 10, 11, 12),
           c=3.0, er_seeds=6, verbose=True):
    """对命名图 + 随机 ER 小图验证 θ_Bethe ≤ E₀。返回 rows。"""
    rows = []
    ok = True
    if named:
        for name, adj in named_graphs().items():
            n = len(adj)
            _, E0_bf = brute_force_Z_E0(adj, beta=None)   # 暴力枚举（小图）
            E0_ilp = _E0_ilp(n, adj)                       # ILP 交叉验证
            assert E0_bf == E0_ilp, (name, E0_bf, E0_ilp)
            E0 = E0_bf
            thetas = []
            for s in seeds:
                th, diff, nit = loopy_minsum_bethe(adj, seed=s, damp=0.5)
                thetas.append((th, diff, nit))
            th_min = min(t[0] for t in thetas)
            viol = th_min - E0
            ok &= (viol <= 1e-9)
            rows.append(dict(kind="named", name=name, n=n, E0=E0,
                             theta_bethe=round(th_min, 6), viol=round(viol, 6)))
            if verbose:
                print(f"{name:14s} n={n} E0={E0}  θ_Bethe(min)={th_min:.6f} "
                      f"viol={viol:+.6f}  {'OK' if viol <= 1e-9 else 'VIOLATION'}")
    if er:
        for n in ns:
            for s in range(er_seeds):
                rng = np.random.default_rng(1000 + n * 100 + s)
                u, v = sample_er_edges(n, c, rng)
                adj = [[] for _ in range(n)]
                for a, b in zip(u.tolist(), v.tolist()):
                    adj[a].append(b)
                    adj[b].append(a)
                E0 = _E0_ilp(n, adj)
                thetas = []
                for sd in seeds:
                    th, diff, nit = loopy_minsum_bethe(adj, seed=sd, damp=0.5)
                    thetas.append(th)
                th_min = min(thetas)
                viol = th_min - E0
                ok &= (viol <= 1e-9)
                rows.append(dict(kind="er", n=n, seed=s, E0=E0,
                                 theta_bethe=round(th_min, 6),
                                 viol=round(viol, 6)))
                if verbose:
                    flag = 'OK' if viol <= 1e-9 else 'VIOLATION'
                    print(f"ER n={n} seed={s} E0={E0}  θ_Bethe(min)={th_min:.6f} "
                          f"viol={viol:+.6f}  {flag}")
    return ok, rows


def run(verbose=True):
    ok, rows = verify(verbose=verbose)
    path = out("finiten", "bethe_upper_bound.json")
    with open(path, "w") as f:
        json.dump(dict(ok=ok, rows=rows), f, indent=1)
    if verbose:
        print(f"\n{'ALL OK' if ok else 'HAS VIOLATION'}  落盘 {path}")
    return ok, rows, path


if __name__ == "__main__":
    run(verbose=True)
