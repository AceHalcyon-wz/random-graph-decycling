"""R220: min-sum 语义仲裁——真 min-sum (B,C) 递归 vs 代码 ms_update (γ,ρ) 递归.

背景（本轮纸面推导）:
  模型 = QZZ C_ij(无相互指向、禁指向已删、根-根禁)的 min-sum。
  按接收方索引消息推导, 每条有向边的真 min-sum 消息是 2 分量 (B, C):
      B_{i→j} = min(E_i(∅), E_i(→j))          [j 删除 或 j 接收 i 的箭]
      C_{i→j} = min(E_i(R), min_{w∈∂i∖j}E_i(→w))  [i 活着且不指向 j]
  接收方聚合:
      E_j(∅)  = 1 + Σ_k min(B_k, C_k)         (= 1 + M)
      E_j(R)  = Σ_k B_k                        (= Bsum)
      E_j(→w) = C_w + Σ_{k≠w} B_k              (min_w = Bsum − D)
  输出:
      B' = min(1 + M, Bsum),  C' = Bsum − D,  D = max_k (B_k − C_k)^+
  能量:
      f̂_i  = min(1 + M_i, Bsum_i, Bsum_i − D_i)   (全邻域)
      f̂_ij = min(2+M_i+M_j, 1+M_i+C_j, 1+M_j+C_i, R_i^{(j)}+C_j, R_j^{(i)}+C_i)
      θ_Bethe = Σf̂_i − Σf̂_ij
  代码 ms_update: (γ',ρ') = (1−W, M−W), W = min(1, M, M−m*),
      m_k = min(γ_k,ρ_k), m* = max{m_k: γ_k>0}; 叶消息 (1,0) ≠ 真值 (0,0)。

本脚本做三方仲裁:
  1. 树上精确 DP 消息（自底向上, ground truth）: 验证 (B,C) loopy 不动点=DP;
  2. 树/小图能量: (B,C) θ vs 代码 θ vs 暴力 E₀;
  3. ER 小图 (n≤12) 上两 functional 的 θ_Bethe 与 E₀ 关系。
落盘: decycling_results/finiten/minsum_semantics_audit.json
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from decycling.paths import out as out_path  # noqa: E402
from decycling.statphys.cavity import brute_force_Z_E0, ms_update  # noqa: E402
from research.finiten.pseudoforest_decycling import (  # noqa: E402
    ilp_pseudoforest_decycling)


def E0_of(adj):
    """精确 E₀：n ≤ 10 暴力枚举，否则 ILP。"""
    n = len(adj)
    edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
    if n <= 10:
        return int(brute_force_Z_E0(adj)[1])
    return int(ilp_pseudoforest_decycling(n, edges))


# ---------------------------------------------------------------------------
# 真 min-sum (B,C) 递归（本脚本推导的实现）
# ---------------------------------------------------------------------------

def bc_update(adj, msg, seed=None):
    """一次 (B,C) 同步更新。msg[(i,j)] = (B, C)。返回新 msg。"""
    new = {}
    for i in range(len(adj)):
        for j in adj[i]:
            ins = [k for k in adj[i] if k != j]
            if not ins:
                new[(i, j)] = (0.0, 0.0)   # 叶: E(∅)=1, E(R)=0 → B=min(1,0)=0, C=0
                continue
            m = [min(msg[(k, i)][0], msg[(k, i)][1]) for k in ins]
            M = float(sum(m))
            bsum = float(sum(msg[(k, i)][0] for k in ins))
            D = max((msg[(k, i)][0] - msg[(k, i)][1]) for k in ins)
            D = max(D, 0.0)
            new[(i, j)] = (min(1.0 + M, bsum), bsum - D)
    return new


def bc_energy(adj, msg):
    """(B,C) 口径的 Bethe 能量 θ = Σf̂_i − Σf̂_ij。"""
    n = len(adj)
    # 每顶点全邻域聚合
    theta = 0.0
    for i in range(n):
        ins = adj[i]
        if not ins:
            fhat_v = min(1.0, 0.0, 0.0)  # 孤点: E(∅)=1,E(R)=0 → 0
            theta += fhat_v
            continue
        M = sum(min(msg[(k, i)][0], msg[(k, i)][1]) for k in ins)
        bsum = sum(msg[(k, i)][0] for k in ins)
        D = max(max((msg[(k, i)][0] - msg[(k, i)][1]) for k in ins), 0.0)
        theta += min(1.0 + M, bsum, bsum - D)
    for i in range(n):
        for j in adj[i]:
            if i < j:
                continue
        # (下面统一在无向边循环里做)
    for i in range(n):
        for j in adj[i]:
            if i >= j:
                continue
            ins_i = [k for k in adj[i] if k != j]
            ins_j = [k for k in adj[j] if k != i]
            M_i = sum(min(msg[(k, i)][0], msg[(k, i)][1]) for k in ins_i) if ins_i else 0.0
            M_j = sum(min(msg[(k, j)][0], msg[(k, j)][1]) for k in ins_j) if ins_j else 0.0
            C_i = msg[(i, j)][1]
            C_j = msg[(j, i)][1]
            R_i = sum(msg[(k, i)][0] for k in ins_i) if ins_i else 0.0
            R_j = sum(msg[(k, j)][0] for k in ins_j) if ins_j else 0.0
            cand = [2.0 + M_i + M_j,
                    1.0 + M_i + C_j,
                    1.0 + M_j + C_i,
                    R_i + C_j,
                    R_j + C_i]
            theta -= min(cand)
    return float(theta)


def bc_solve(adj, iters=3000, tol=1e-13, n_start=8, seed=0):
    """多起点 loopy (B,C), 返回 (最优 msg, 最小 θ, 收敛与否)。"""
    rng = np.random.default_rng(seed)
    best = (None, np.inf)
    conv_any = False
    for s in range(n_start):
        msg = {}
        for i in range(len(adj)):
            for j in adj[i]:
                msg[(i, j)] = (float(rng.random()), float(rng.random()))
        conv = False
        for _ in range(iters):
            new = bc_update(adj, msg)
            diff = max(max(abs(new[k][0] - msg[k][0]),
                           abs(new[k][1] - msg[k][1])) for k in msg)
            msg = new
            if diff < tol:
                conv = True
                break
        conv_any = conv_any or conv
        th = bc_energy(adj, msg)
        if th < best[1]:
            best = (dict(msg), th)
    return best[0], best[1], conv_any


# ---------------------------------------------------------------------------
# 树上精确 DP（ground truth 消息）
# ---------------------------------------------------------------------------

def tree_dp_messages(adj, root=0):
    """树上精确 min-sum 消息 (B,C)：两次 DFS（上行聚合 + 下行传出）。

    返回 msg[(i,j)] = (B_{i→j}, C_{i→j})。树上不动点唯一, 与 loopy 极限应逐位一致。
    E_i(∅) = 1 + Σ_{k∈∂i∖j} min(B_k,C_k);  E_i(R) = Σ B_k;
    E_i(→w) = C_w + Σ_{k≠w} B_k;
    B_{i→j} = min(E_i(∅), E_i(→j));  C_{i→j} = min(E_i(R), min_{w≠j} E_i(→w)).
    """
    n = len(adj)
    par = [-1] * n
    order = []
    stack = [root]
    seen = {root}
    while stack:
        v = stack.pop()
        order.append(v)
        for w in adj[v]:
            if w not in seen:
                seen.add(w)
                par[w] = v
                stack.append(w)
    # 上行: 对每个顶点 v, 计算"朝父方向的聚合"需要子方向消息
    # up[(v,parent)] = (B_{v→parent}, C_{v→parent})
    up = {}
    for v in reversed(order):
        p = par[v]
        kids = [w for w in adj[v] if w != p] if p != -1 else list(adj[v])
        # v 的聚合（把所有邻居都视为输入; 对根, 全部邻居; 对非根, 先聚合子再算朝父）
        # 子方向消息已算好 (up[(w,v)])
        Ms = [min(up[(w, v)][0], up[(w, v)][1]) for w in kids]
        Bs = [up[(w, v)][0] for w in kids]
        Cs = [up[(w, v)][1] for w in kids]
        M = sum(Ms)
        bsum = sum(Bs)
        D = max([b - c for b, c in zip(Bs, Cs)] + [0.0])
        E_empty = 1.0 + M
        E_root = bsum
        # E(→w) = C_w + bsum − B_w
        if kids:
            min_point = min(Cw + bsum - Bw for Cw, Bw in zip(Cs, Bs))
        else:
            min_point = np.inf
        B = min(E_empty, min_point)          # E(→parent)=bsum (parent 是接收方)
        # 对非根: 接收方是 parent, E(→parent) = bsum
        if p != -1:
            E_point_parent = bsum
            B = min(E_empty, E_point_parent)
        else:
            B = None  # 根的"朝父"消息不存在
        C = min(E_root, min_point) if kids else E_root  # kids 为空: min=∞ → C=E_root
        if p != -1:
            up[(v, p)] = (float(B), float(C))
    # 下行: 对每个顶点 v 计算朝每个孩子方向的消息
    down = {}
    for v in order:
        p = par[v]
        neigh = list(adj[v])
        # v 的输入 = 所有邻居的方向消息
        ins = []
        for w in neigh:
            if w == p:
                if p != -1:
                    ins.append(down[(p, v)])
            else:
                ins.append(up[(w, v)])
        Ms = [min(b, c) for b, c in ins]
        Bs = [b for b, _ in ins]
        Cs = [c for _, c in ins]
        M_all = sum(Ms)
        bsum_all = sum(Bs)
        D_all = max([b - c for b, c in zip(Bs, Cs)] + [0.0])
        E_empty = 1.0 + M_all
        E_root = bsum_all
        # 对每个孩子 w (w ≠ parent): 消息 v→w 的输入集 = 邻居去掉 w
        for w in neigh:
            if w == p:
                continue
            idx = neigh.index(w)
            M = M_all - Ms[idx]
            bsum = bsum_all - Bs[idx]
            D = D_all
            # 去掉 w 后 D 可能变化: 重算
            D = max([b - c for t, (b, c) in enumerate(zip(Bs, Cs)) if t != idx] + [0.0])
            E_point_w = bsum          # v 指向 w: 输入(去掉 w)须 ∈ {∅, →v}: Σ B
            Cw = Cs[idx]
            min_point = min(Ct + bsum - Bt
                            for t, (Ct, Bt) in enumerate(zip(Cs, Bs)) if t != idx) \
                if len(neigh) > 2 else np.inf
            B = min(E_empty, E_point_w)
            C = min(E_root, min_point) if len(neigh) > 2 else E_root
            down[(v, w)] = (float(B), float(C))
    msg = {}
    for v in range(n):
        for w in adj[v]:
            if par[v] == w:
                msg[(v, w)] = up[(v, w)]
            else:
                msg[(v, w)] = down[(v, w)]
    return msg


def tree_dp_energy(adj, msg):
    """用 DP 消息算 θ（与 bc_energy 同公式）。"""
    return bc_energy(adj, msg)


# ---------------------------------------------------------------------------
# 代码口径 (γ,ρ)：直接用核心库 ms_update 的标量版
# ---------------------------------------------------------------------------

def code_update_scalar(adj, msg):
    """代码 ms_update 的标量版: msg[(i,j)] = (γ, ρ)。"""
    new = {}
    for i in range(len(adj)):
        for j in adj[i]:
            ins = [k for k in adj[i] if k != j]
            if not ins:
                new[(i, j)] = (1.0, 0.0)
                continue
            m = [min(msg[(k, i)][0], msg[(k, i)][1]) for k in ins]
            M = float(sum(m))
            cand = [m[t] for t, k in enumerate(ins) if msg[(k, i)][0] > 0.0]
            mstar = max(cand) if cand else 0.0
            W = min(1.0, M, M - mstar)
            new[(i, j)] = (1.0 - W, M - W)
    return new


def code_energy_scalar(adj, msg):
    """代码口径能量: f̂_i = W(全邻域), f̂_ij = min(γi+γj, [γi>0]mj, [γj>0]mi)."""
    n = len(adj)
    theta = 0.0
    for i in range(n):
        ins = adj[i]
        if not ins:
            theta += min(1.0, 0.0, 0.0)
            continue
        m = [min(msg[(k, i)][0], msg[(k, i)][1]) for k in ins]
        M = float(sum(m))
        cand = [m[t] for t, k in enumerate(ins) if msg[(k, i)][0] > 0.0]
        mstar = max(cand) if cand else 0.0
        theta += min(1.0, M, M - mstar)
    for i in range(n):
        for j in adj[i]:
            if i >= j:
                continue
            gi, ri = msg[(i, j)]
            gj, rj = msg[(j, i)]
            mi, mj = min(gi, ri), min(gj, rj)
            terms = [gi + gj]
            if gi > 0:
                terms.append(mj)
            if gj > 0:
                terms.append(mi)
            theta -= min(terms)
    return float(theta)


def code_solve(adj, iters=5000, tol=1e-13, n_start=8, seed=0):
    rng = np.random.default_rng(seed)
    best = (None, np.inf)
    conv_any = False
    for s in range(n_start):
        msg = {}
        for i in range(len(adj)):
            for j in adj[i]:
                msg[(i, j)] = (float(rng.random()), float(rng.random()) * 2.0)
        conv = False
        for _ in range(iters):
            new = code_update_scalar(adj, msg)
            diff = max(max(abs(new[k][0] - msg[k][0]),
                           abs(new[k][1] - msg[k][1])) for k in msg)
            msg = new
            if diff < tol:
                conv = True
                break
        conv_any = conv_any or conv
        th = code_energy_scalar(adj, msg)
        if th < best[1]:
            best = (dict(msg), th)
    return best[0], best[1], conv_any


# ---------------------------------------------------------------------------
# 测试图
# ---------------------------------------------------------------------------

def path_graph(n):
    return [[j for j in (i - 1, i + 1) if 0 <= j < n] for i in range(n)]


def cycle_graph(n):
    return [[(i - 1) % n, (i + 1) % n] for i in range(n)]


def star_graph(n):
    return [[j for j in range(n) if j != 0]] + [[0] for _ in range(n - 1)]


def k4():
    return [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]


def k23():
    # K_{2,3}: 0,1 一部; 2,3,4 另一部
    adj = [[] for _ in range(5)]
    for a in (0, 1):
        for b in (2, 3, 4):
            adj[a].append(b)
            adj[b].append(a)
    return [sorted(a) for a in adj]


def theta_graph(L):
    """两 hub 0,1 + 三条长 L 内部不交路 (L≥1: L=1 即直接三重边→用 K_{2,3} 变体)。"""
    # hub 0,1; 每条路 L 个内部顶点
    adj = [[] for _ in range(2 + 3 * L)]
    def link(u, v):
        adj[u].append(v)
        adj[v].append(u)
    nxt = 2
    paths = []
    for _ in range(3):
        chain = [nxt + t for t in range(L)]
        nxt += L
        paths.append(chain)
    for ch in paths:
        link(0, ch[0]) if ch else link(0, 1)
        for a, b in zip(ch, ch[1:]):
            link(a, b)
        link(ch[-1], 1) if ch else link(1, 0)
    return [sorted(a) for a in adj]


def er_graph(n, c, seed):
    rng = np.random.default_rng(seed)
    p = c / (n - 1)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)
             if rng.random() < p]
    adj = [[] for _ in range(n)]
    for i, j in edges:
        adj[i].append(j)
        adj[j].append(i)
    return [sorted(a) for a in adj]


# ---------------------------------------------------------------------------
# 主流程
# ---------------------------------------------------------------------------

def main():
    res = {"trees": [], "named": [], "er": [], "notes": []}

    # ---- 1. 树: DP 消息 = (B,C) loopy 不动点? 两口径能量 = 0? ----
    for n in [2, 3, 4, 5, 6, 7, 8, 10, 14, 20]:
        adj = path_graph(n)
        dp = tree_dp_messages(adj)
        e_dp = tree_dp_energy(adj, dp)
        bc_msg, bc_th, bc_conv = bc_solve(adj)
        cd_msg, cd_th, cd_conv = code_solve(adj)
        # DP vs loopy (B,C) 消息差
        dmsg = max(max(abs(dp[k][0] - bc_msg[k][0]),
                       abs(dp[k][1] - bc_msg[k][1])) for k in dp) \
            if bc_msg is not None else float('nan')
        star = star_graph(n)
        dp_s = tree_dp_messages(star)
        e_dp_s = tree_dp_energy(star, dp_s)
        bc_msg_s, bc_th_s, _ = bc_solve(star)
        cd_msg_s, cd_th_s, _ = code_solve(star)
        res["trees"].append(dict(
            graph=f"path{n}", E0=0,
            dp_energy=e_dp, bc_loopy_energy=bc_th, bc_conv=bc_conv,
            code_energy=cd_th, code_conv=cd_conv,
            dp_vs_bc_msg_maxdiff=dmsg,
            star_dp=e_dp_s, star_bc=bc_th_s, star_code=cd_th_s))

    # 完全二叉树深度3 (15 顶点)
    def btree(depth):
        n = 2 ** (depth + 1) - 1
        adj = [[] for _ in range(n)]
        for v in range(n):
            for w in (2 * v + 1, 2 * v + 2):
                if w < n:
                    adj[v].append(w)
                    adj[w].append(v)
        return [sorted(a) for a in adj]

    adj = btree(3)
    dp = tree_dp_messages(adj)
    bc_msg, bc_th, _ = bc_solve(adj)
    cd_msg, cd_th, _ = code_solve(adj)
    dmsg = max(max(abs(dp[k][0] - bc_msg[k][0]),
                   abs(dp[k][1] - bc_msg[k][1])) for k in dp)
    res["trees"].append(dict(graph="bin tree d3 (n=15)", E0=0,
                             dp_energy=tree_dp_energy(adj, dp),
                             bc_loopy_energy=bc_th, code_energy=cd_th,
                             dp_vs_bc_msg_maxdiff=dmsg))

    # ---- 2. 命名图 + 环: 能量对比 vs 暴力 E₀ ----
    named = {
        "C3": cycle_graph(3), "C4": cycle_graph(4), "C6": cycle_graph(6),
        "K4": k4(), "K23": k23(), "theta_L2": theta_graph(2),
        "theta_L3": theta_graph(3), "path4+chord": None,
    }
    # path4 + 弦: 0-1-2-3-0 三角? 构造: 4-圈加一条弦
    adj = path_graph(4)
    adj[0].append(3)
    adj[3].append(0)
    named["path4+chord"] = [sorted(a) for a in adj]

    for name, adj in named.items():
        E0 = E0_of(adj)
        _, bc_th, bc_conv = bc_solve(adj, n_start=16)
        _, cd_th, cd_conv = code_solve(adj, n_start=16)
        res["named"].append(dict(graph=name, n=len(adj), E0=int(E0),
                                 bc_theta=bc_th, bc_conv=bc_conv,
                                 code_theta=cd_th, code_conv=cd_conv,
                                 bc_le_E0=bool(bc_th <= E0 + 1e-9),
                                 code_le_E0=bool(cd_th <= E0 + 1e-9)))

    # ---- 3. ER 小图 ----
    rng = np.random.default_rng(7)
    for n in [8, 10, 12]:
        for c in [3.0]:
            for s in range(8):
                adj = er_graph(n, c, int(rng.integers(1e9)))
                E0 = E0_of(adj)
                _, bc_th, _ = bc_solve(adj, n_start=12)
                _, cd_th, _ = code_solve(adj, n_start=12)
                res["er"].append(dict(n=n, c=c, seed=s, E0=int(E0),
                                      bc_theta=bc_th, code_theta=cd_th,
                                      bc_le_E0=bool(bc_th <= E0 + 1e-9),
                                      code_le_E0=bool(cd_th <= E0 + 1e-9)))

    # 摘要
    t = res["trees"]
    res["summary"] = {
        "bc_tree_energy_max_abs": max(abs(r["bc_loopy_energy"]) for r in t),
        "code_tree_energy_max_abs": max(abs(r["code_energy"]) for r in t),
        "dp_vs_bc_msg_maxdiff": max(r["dp_vs_bc_msg_maxdiff"] for r in t),
        "named_bc_violations": sum(0 if r["bc_le_E0"] else 1 for r in res["named"]),
        "named_code_violations": sum(0 if r["code_le_E0"] else 1 for r in res["named"]),
        "er_bc_violations": sum(0 if r["bc_le_E0"] else 1 for r in res["er"]),
        "er_code_violations": sum(0 if r["code_le_E0"] else 1 for r in res["er"]),
    }

    p = Path(out_path("finiten", "minsum_semantics_audit.json"))
    p.write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res["summary"], indent=1))
    print("named:")
    for r in res["named"]:
        print(f"  {r['graph']:>12} n={r['n']} E0={r['E0']} "
              f"bc={r['bc_theta']:+.4f} code={r['code_theta']:+.4f} "
              f"bcOK={r['bc_le_E0']} codeOK={r['code_le_E0']}")
    print("trees:")
    for r in res["trees"]:
        print(f"  {r['graph']:>18} dp={r['dp_energy']:+.2e} "
              f"bc={r['bc_loopy_energy']:+.2e} code={r['code_energy']:+.2e} "
              f"msgdiff={r['dp_vs_bc_msg_maxdiff']:.2e}")


if __name__ == "__main__":
    main()
