"""R221b: 严格模型对数域 BP + 规范不变 Bethe 自由能 → θ_Bethe^strict 三方裁决.

模型 = QZZ C_ij 严格版 (_edge_ok)。消息 (l0, lR, lX) = ln(未归一化 ν)，
接收方索引（ν(∅), ν(R), ν(→接收方) 三类相容和）。

顶点 i 对消息 i→j（输入 K=∂i∖j）:
  lb0 = −β + Σ_K l0_k          [b_i(∅)]
  lbR = Σ_K lR_k               [b_i(R) = b_i(→j)，空腔等价]
  lbX(x) = lX_x + Σ_{K∖x} lR_k [b_i(→x), x∈K]
  l0' = LSE(lb0, lbR, {lbX(x): x∈K})        [ν(∅) = 全空腔和]
  lR' = LSE(lb0, lbR)                        [ν(R) = b(∅)+b(→j)]
  lX' = LSE(lbR, {lbX(x): x∈K})             [ν(→j) = b(R)+Σ b(→x), x≠j]

Bethe 自由能（规范不变）:
  ln z_i = LSE(lb0, lbR, {lbX(x): x∈∂i})  （全邻域）
  ln z_ij = LSE 五个相容模式（见正文）
  Φ(β) = (1/β)[Σ_i ln z_i − Σ_ij ln z_ij],  θ_Bethe = −lim_{β→∞} Φ(β)
树上验证: Φ(β) = (1/β) ln Z_exact（对 brute_force_Z_E0 的 Z）。
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from decycling.paths import out as out_path  # noqa: E402
from decycling.statphys.cavity import brute_force_Z_E0  # noqa: E402
from research.finiten.pseudoforest_decycling import (  # noqa: E402
    ilp_pseudoforest_decycling)
from research.statphys.minsum_semantics_audit import (  # noqa: E402
    code_solve, cycle_graph, k4, k23, theta_graph, path_graph, star_graph,
    er_graph)


def lse(*args):
    m = max(args)
    if m == -math.inf:
        return m
    return m + math.log(sum(math.exp(a - m) for a in args))


def strict_bp(adj, beta, iters=8000, tol=1e-13, damp=0.5, n_start=3, seed=0):
    """对数域 loopy BP，多起点 + 阻尼。返回 (msgs, converged)。"""
    rng = np.random.default_rng(seed)
    best, best_conv = None, False
    for s in range(n_start):
        msg = {(i, j): (rng.uniform(-1, 0), rng.uniform(-1, 0),
                        rng.uniform(-1, 0))
               for i in range(len(adj)) for j in adj[i]}
        conv = False
        for _ in range(iters):
            new = {}
            for i in range(len(adj)):
                K_all = adj[i]
                for j in K_all:
                    K = [k for k in K_all if k != j]
                    lb0 = -beta + sum(msg[(k, i)][0] for k in K) if K else -beta
                    lbR = sum(msg[(k, i)][1] for k in K) if K else 0.0
                    lbX = {}
                    for x in K:
                        s = sum(msg[(k, i)][1] for k in K if k != x)
                        lbX[x] = msg[(x, i)][2] + s
                    rest = [lbX[x] for x in K]
                    n0 = lse(lb0, lbR, *rest)
                    nR = lse(lb0, lbR)
                    nX = lse(lbR, *rest) if rest else lbR
                    o = msg[(i, j)]
                    new[(i, j)] = (damp * n0 + (1 - damp) * o[0],
                                   damp * nR + (1 - damp) * o[1],
                                   damp * nX + (1 - damp) * o[2])
            diff = max(max(abs(new[k][t] - msg[k][t]) for t in range(3))
                       for k in msg)
            msg = new
            if diff < tol:
                conv = True
                break
        if conv:
            return msg, True
        best = msg
    return best, False


def bethe_free_energy(adj, beta, msg):
    """Φ(β) = (1/β)[Σ ln z_i − Σ ln z_ij]（消息为对数域未归一化）。"""
    lnz_sum = 0.0
    for i in range(len(adj)):
        K = adj[i]
        lb0 = -beta + sum(msg[(k, i)][0] for k in K) if K else -beta
        lbR = sum(msg[(k, i)][1] for k in K) if K else 0.0
        lbX = [msg[(x, i)][2] + sum(msg[(k, i)][1] for k in K if k != x)
               for x in K]
        lnz_sum += lse(lb0, lbR, *lbX) if K else lse(lb0, lbR)
    lnz_edge = 0.0
    for i in range(len(adj)):
        for j in adj[i]:
            if i >= j:
                continue
            Ki = [k for k in adj[i] if k != j]
            Kj = [k for k in adj[j] if k != i]
            lb0i = -beta + sum(msg[(k, i)][0] for k in Ki) if Ki else -beta
            lbRi = sum(msg[(k, i)][1] for k in Ki) if Ki else 0.0
            lbXi = [msg[(x, i)][2] + sum(msg[(k, i)][1] for k in Ki if k != x)
                    for x in Ki]
            lb0j = -beta + sum(msg[(k, j)][0] for k in Kj) if Kj else -beta
            lbRj = sum(msg[(k, j)][1] for k in Kj) if Kj else 0.0
            lbXj = [msg[(x, j)][2] + sum(msg[(k, j)][1] for k in Kj if k != x)
                    for x in Kj]
            alive_i = lse(lbRi, *lbXi) if lbXi else lbRi   # i 活不指向 j
            alive_j = lse(lbRj, *lbXj) if lbXj else lbRj
            # 五个相容模式（互斥覆盖全部合法边组态）
            m1 = lb0i + lb0j                                    # (∅,∅)
            m2 = lb0i + alive_j                                 # (∅, j 活≠→i)
            m3 = alive_i + lb0j                                 # (i 活≠→j, ∅)
            m4 = lbRi + alive_j                                 # (i→j, j 活≠→i)
            m5 = lbRj + alive_i                                 # (j→i, i 活≠→j)
            lnz_edge += lse(m1, m2, m3, m4, m5)
    return (lnz_sum - lnz_edge) / beta


def E0_of(adj):
    n = len(adj)
    edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
    if n <= 10:
        return int(brute_force_Z_E0(adj)[1])
    return int(ilp_pseudoforest_decycling(n, edges))


def main():
    res = {"trees": [], "cyclic": []}

    # ---- 树上验证: Φ(β) = (1/β) ln Z_exact ----
    for name, adj in [("path4", path_graph(4)), ("star5", star_graph(5)),
                      ("path7", path_graph(7))]:
        Z, _ = brute_force_Z_E0(adj, beta=2.5)
        msg, conv = strict_bp(adj, 2.5, n_start=2, seed=1)
        phi = bethe_free_energy(adj, 2.5, msg)
        exact = math.log(Z) / 2.5
        res["trees"].append(dict(graph=name, beta=2.5, phi=phi,
                                 exact_phi=exact, diff=phi - exact))
        print(f"tree {name}: Φ_BP={phi:.10f} (1/β)lnZ={exact:.10f} "
              f"diff={phi - exact:.2e} conv={conv}")

    # ---- 循环图: θ_Bethe^strict(β→∞ 外推) vs θ_code vs E₀ ----
    tests = {"C3": cycle_graph(3), "C4": cycle_graph(4), "C6": cycle_graph(6),
             "C8": cycle_graph(8), "K4": k4(), "K23": k23(),
             "theta_L2": theta_graph(2), "theta_L3": theta_graph(3)}
    rng = np.random.default_rng(23)
    for n in (8, 10, 12):
        for s in range(4):
            tests[f"er{n}_{s}"] = er_graph(n, 3.0, int(rng.integers(1e9)))

    for name, adj in tests.items():
        E0 = E0_of(adj)
        phis, betas = [], []
        msgs = None
        ok = True
        for beta in (4.0, 8.0, 16.0, 32.0):
            msgs, conv = strict_bp(adj, beta, n_start=2, seed=42,
                                   iters=12000)
            if not conv:
                ok = False
            phis.append(bethe_free_energy(adj, beta, msgs))
            betas.append(beta)
        # θ = −lim Φ: 用最后两点线性外推 in 1/β
        x = [1.0 / b for b in betas[-2:]]
        y = phis[-2:]
        slope = (y[1] - y[0]) / (x[1] - x[0]) if x[1] != x[0] else 0.0
        theta_strict = -y[1]
        _, th_c, _ = code_solve(adj, n_start=12, iters=8000, seed=42)
        res["cyclic"].append(dict(graph=name, n=len(adj), E0=int(E0),
                                  theta_strict=theta_strict,
                                  theta_code=th_c, converged=bool(ok),
                                  phis=phis, betas=betas))
        print(f"{name:>10} n={len(adj):>3} E0={E0} θ_strict={theta_strict:+8.4f} "
              f"θ_code={th_c:+8.4f} conv={ok}")

    res["summary"] = {
        "strict_viol": sum(0 if g["theta_strict"] <= g["E0"] + 1e-9 else 1
                           for g in res["cyclic"]),
        "code_viol": sum(0 if g["theta_code"] <= g["E0"] + 1e-9 else 1
                         for g in res["cyclic"]),
    }
    print(json.dumps(res["summary"]))
    p = Path(out_path("finiten", "strict_bethe_free_energy.json"))
    p.write_text(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
