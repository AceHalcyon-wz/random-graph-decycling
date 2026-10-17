"""R221: 严格模型真 min-sum 的有限 β BP 退火 → θ_true vs θ_code vs E₀ 三方裁决.

严格模型 = QZZ C_ij (_edge_ok): 禁指向已删、禁相互指向、根-根禁、根-指向他边禁.
接收方索引消息 m[(i,j)] = (n0, nR, nX)（未归一化，n 的语义：
  n0 = Σ_{σ_i ≠ →j} b_i      —— 接收方 j 删除时发送方 i 的相容belief和
  nR = b_i(∅) + b_i(→j)      —— 接收方 j 为根时
  nX = b_i(R) + Σ_{x≠j} b_i(→x) —— 接收方 j 指向 i 时
顶点 i 的 cavity belief（输入 k∈∂i 的消息给出 (n0_k, nR_k, nX_k)）:
  b_i(∅)  = e^{-β}·Π_k n0_k
  b_i(R)  = Π_k nR_k
  b_i(→x) = nX_x·Π_{k≠x} nR_k   (x∈∂i)
输出:
  n0' = b(∅)+b(R)+Σ_{x≠j}b(→x);  nR' = b(∅)+b(→j);  nX' = b(R)+Σ_{x≠j}b(→x)
β→∞ 时 −(1/β)ln n → 率 (a, b, c)，θ_Bethe^true = Σf̂_i − Σf̂_ij（见 bc_energy 口径）。
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from decycling.paths import out as out_path  # noqa: E402
from decycling.statphys.cavity import brute_force_Z_E0  # noqa: E402
from research.finiten.pseudoforest_decycling import (  # noqa: E402
    ilp_pseudoforest_decycling)
from research.statphys.minsum_semantics_audit import (  # noqa: E402
    bc_energy, code_solve, cycle_graph, k4, k23, theta_graph, path_graph,
    star_graph, er_graph)


def strict_bp_solve(adj, beta, iters=4000, tol=1e-14, n_start=4, seed=0,
                    init_msgs=None):
    """严格模型 loopy BP（固定 β）。返回最优 (msgs, 阻尼后收敛?)。"""
    rng = np.random.default_rng(seed)
    best = None
    for s in range(n_start):
        if init_msgs is not None and s == 0:
            msg = {k: tuple(v) for k, v in init_msgs.items()}
        else:
            msg = {(i, j): (float(rng.random()) + 0.5,) * 3
                   for i in range(len(adj)) for j in adj[i]}
        conv = False
        for _ in range(iters):
            new = {}
            for i in range(len(adj)):
                ins = adj[i]
                b0 = np.exp(-beta) * float(np.prod([msg[(k, i)][0] for k in ins])) if ins else np.exp(-beta)
                bR = float(np.prod([msg[(k, i)][1] for k in ins])) if ins else 1.0
                bX = {}
                for x in ins:
                    prod = 1.0
                    for k in ins:
                        if k != x:
                            prod *= msg[(k, i)][1]
                    bX[x] = msg[(x, i)][2] * prod
                for j in ins:
                    s0 = b0 + bR + sum(v for x, v in bX.items() if x != j)
                    sR = b0 + bX[j]
                    sX = bR + sum(v for x, v in bX.items() if x != j)
                    # 阻尼（对数域线性平均，分布级安全：这里用值域线性阻尼）
                    o = msg[(i, j)]
                    new[(i, j)] = (0.5 * s0 + 0.5 * o[0],
                                   0.5 * sR + 0.5 * o[1],
                                   0.5 * sX + 0.5 * o[2])
            diff = max(max(abs(new[k][t] - msg[k][t]) / max(1.0, abs(msg[k][t]))
                           for t in range(3)) for k in msg)
            msg = new
            if diff < tol:
                conv = True
                break
        if best is None or conv:
            best = (msg, conv)
            if conv:
                break
    return best


def rates_from_msgs(adj, msg, beta):
    """从大 β 消息提取率 (a, b, c) = −(1/β)ln(n)。"""
    r = {}
    for k, (n0, nR, nX) in msg.items():
        r[k] = (-np.log(max(n0, 1e-300)) / beta,
                -np.log(max(nR, 1e-300)) / beta,
                -np.log(max(nX, 1e-300)) / beta)
    return r


def true_theta_from_rates(adj, r):
    """率口径 θ_true = Σf̂_i − Σf̂_ij（率 = 绝对代价，BP 规范已定）。"""
    theta = 0.0
    for i in range(len(adj)):
        ins = adj[i]
        if not ins:
            theta += min(1.0, 0.0, 0.0)
            continue
        A = sum(r[(k, i)][0] for k in ins)
        B = sum(r[(k, i)][1] for k in ins)
        pts = [r[(x, i)][2] + B - r[(x, i)][1] for x in ins]
        theta += min(1.0 + A, B, min(pts))
    for i in range(len(adj)):
        for j in adj[i]:
            if i >= j:
                continue
            ins_i = [k for k in adj[i] if k != j]
            ins_j = [k for k in adj[j] if k != i]
            Ai = sum(r[(k, i)][0] for k in ins_i) if ins_i else 0.0
            Aj = sum(r[(k, j)][0] for k in ins_j) if ins_j else 0.0
            ci = r[(i, j)][2]
            cj = r[(j, i)][2]
            Bi = sum(r[(k, i)][1] for k in ins_i) if ins_i else 0.0
            Bj = sum(r[(k, j)][1] for k in ins_j) if ins_j else 0.0
            cand = [2.0 + Ai + Aj, 1.0 + Ai + cj, 1.0 + Aj + ci,
                    Bi + cj, Bj + ci]
            theta -= min(cand)
    return float(theta)


def E0_of(adj):
    n = len(adj)
    edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
    if n <= 10:
        return int(brute_force_Z_E0(adj)[1])
    return int(ilp_pseudoforest_decycling(n, edges))


def main():
    res = {"graphs": []}
    tests = {
        "path6": path_graph(6), "star5": star_graph(5),
        "C3": cycle_graph(3), "C4": cycle_graph(4), "C6": cycle_graph(6),
        "C8": cycle_graph(8), "K4": k4(), "K23": k23(),
        "theta_L2": theta_graph(2), "theta_L3": theta_graph(3),
    }
    rng = np.random.default_rng(23)
    for n in (8, 10, 12):
        for s in range(4):
            tests[f"er{n}_{s}"] = er_graph(n, 3.0, int(rng.integers(1e9)))

    for name, adj in tests.items():
        E0 = E0_of(adj)
        # 退火：β 逐级升高，热启动
        msgs = None
        conv_info = []
        for beta in (4.0, 8.0, 16.0, 32.0, 64.0):
            msgs, conv = strict_bp_solve(adj, beta, iters=6000, n_start=2,
                                         seed=hash(name) % 1000, init_msgs=msgs)
            conv_info.append((beta, bool(conv)))
        r = rates_from_msgs(adj, msgs, beta=64.0)
        th_t = true_theta_from_rates(adj, r)
        _, th_c, _ = code_solve(adj, n_start=12, iters=8000,
                                seed=hash(name) % 1000)
        # 树上真消息应全零
        maxrate = max(max(v) for v in r.values()) if len(adj) > 1 else 0.0
        res["graphs"].append(dict(
            graph=name, n=len(adj), E0=int(E0), theta_true=th_t,
            theta_code=th_c, max_rate=float(maxrate),
            true_le_E0=bool(th_t <= E0 + 1e-9),
            code_le_E0=bool(th_c <= E0 + 1e-9),
            conv=conv_info))
        print(f"{name:>10} n={len(adj):>3} E0={E0} θ_true={th_t:+8.4f} "
              f"θ_code={th_c:+8.4f} maxrate={maxrate:.3f} "
              f"trueOK={th_t <= E0 + 1e-9} codeOK={th_c <= E0 + 1e-9}")

    res["summary"] = {
        "true_violations": sum(0 if g["true_le_E0"] else 1 for g in res["graphs"]),
        "code_violations": sum(0 if g["code_le_E0"] else 1 for g in res["graphs"]),
        "mean_diff_code_true": float(np.mean([g["theta_code"] - g["theta_true"]
                                              for g in res["graphs"]])),
    }
    print(json.dumps(res["summary"], indent=1))
    p = Path(out_path("finiten", "strict_bp_true_theta.json"))
    p.write_text(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
