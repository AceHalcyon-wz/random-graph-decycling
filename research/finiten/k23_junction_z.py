"""R396: K_{2,3} 块链/环的 Zhou 模型精确 Z（junction-tree 路径 DP）— MV 大 n 检验载体.

结构（R295 记号）: G_k = k 个 K_{2,3} 块；块 i 有 hubs (a_i, a_{i+1}) + 3 spokes；
  内部 hub a_i 度 6（两块各 3 spokes），端 hub 度 3；spoke 度 2。
路径分解: bag_i = {a_i, a_{i+1}} ∪ spokes_i；bag_i ∩ bag_{i+1} = {a_{i+1}}。
  转移矩阵 T_i[(s_{a_i}, s_{a_{i+1}})] = Σ_{3 spoke 态} Π_e ψ（_edge_ok 因子）。
  Z_chain = 1^T T_1 T_2 … T_k 1；Z_ring = Tr(Π T_i)。
状态（cavity 语义）: states_of(v) = [EMPTY, ROOT] + 邻居（POINT 目标随顶点而异）。

用途: lnZ_exact/n vs lnZ_Bethe/n（strict_bp 的 Φ, lnZ_B/n = −βΦ）沿 n 收敛曲线 —
  MV loop series 在 F13 线性 gap 族（危机截断机制所在）上的大 n 检验。
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import numpy as np
import itertools

from decycling.statphys.cavity import _edge_ok, EMPTY
from research.finiten.chain_gap_rigorous import build_chain, build_ring
from research.statphys.strict_bethe_free_energy import strict_bp, bethe_free_energy


def build_k23_chain(k):
    """复用 chain_gap_rigorous 的构造：返回 (n, edges, hub_left_of_block)。"""
    n, adj, _ = build_chain(k)
    edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
    return n, edges, adj


def build_k23_ring(k):
    n, adj, _ = build_ring(k)
    edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
    return n, edges, adj


def z_k23_chain_dp(k, beta):
    """链版精确 Z：hub 状态矩阵连乘。hub 编号按 build_chain 的输出（块 i 的 hubs = 块内度 6/3 顶点对）。"""
    n, edges, adj = build_k23_chain(k)
    return z_general_path_dp(n, adj, beta, ring=False)


def z_k23_ring_dp(k, beta):
    n, adj, _ = build_k23_ring(k)
    return z_general_path_dp(n, adj, beta, ring=True)


def z_general_path_dp(n, adj, beta, ring):
    """通用: 找出块-共享顶点（度 ≥ 3 且被多个"块"共享）作路径骨架。
    对 K23 链/环: 直接用度序列识别 hubs（度 6 内部 / 3 端 / 6 环全），
    spokes = 度 2 顶点；块 = 相邻 hub 对 + 其公共度-2 邻居集。"""
    deg = [len(adj[v]) for v in range(n)]
    hubs = [v for v in range(n) if deg[v] >= 3]
    spokes = [v for v in range(n) if deg[v] == 2]
    # hub 顺序（链: 沿路径; 环: 沿环）: 用 spokes 的公共邻居结构排序
    # 块识别: 对每对 hubs (u,w), 公共度-2 邻居数 = 3 → 一个块
    blocks = []
    for i, u in enumerate(hubs):
        for w in hubs[i+1:]:
            common = set(adj[u]) & set(adj[w])
            common = {c for c in common if deg[c] == 2}
            if len(common) == 3:
                blocks.append((u, w, sorted(common)))
    assert len(blocks) == (len(hubs) - (0 if not ring else 0)), \
        f"block count mismatch: {len(blocks)} blocks, {len(hubs)} hubs"
    # 排序块成链: 依 hub 共享关系
    blocks = order_blocks(blocks, ring)
    states = {v: ([EMPTY, -1] + list(adj[v])) for v in range(n)}
    mats = []
    for (u, w, sp) in blocks:
        su_list, sw_list = states[u], states[w]
        T = np.zeros((len(su_list), len(sw_list)))
        for iu, su in enumerate(su_list):
            for iw, sw in enumerate(sw_list):
                acc = 0.0
                for xs in itertools.product(*[states[s] for s in sp]):
                    wgt = 1.0
                    ok = True
                    # 块内全部 6 条边: (u,sp), (w,sp)
                    for idx, s in enumerate(xs):
                        if not _edge_ok(su, s, u, sp[idx]): ok = False; break
                        if not _edge_ok(sw, s, w, sp[idx]): ok = False; break
                    if not ok: continue
                    for idx, s in enumerate(xs):
                        wgt *= np.exp(-beta) if s == EMPTY else 1.0
                    acc += wgt
                # hub 空权与 hub 度: hub 的空/非空权由矩阵连乘的"每 hub 一次"记账 —
                # 在 T 内乘入 u 的顶点权（w 的权由下一块乘）→ 端点另补
                T[iu, iw] = acc * (np.exp(-beta) if su == EMPTY else 1.0)
        mats.append(T)
    # 首块 u 端权 & 末块 w 端权: 连乘后乘 end 权
    if not ring:
        Z = mats[0]
        for T in mats[1:]:
            Z = Z @ T
        # 末块 w 端权
        u0, wL, _ = blocks[0]
        wEnd, _, _ = blocks[-1]
        v_end = np.array([np.exp(-beta) if s == EMPTY else 1.0 for s in states[wEnd]])
        Z = (Z @ v_end).sum()
        return float(Z)
    else:
        Zm = mats[0]
        for T in mats[1:]:
            Zm = Zm @ T
        return float(np.trace(Zm))


def order_blocks(blocks, ring):
    """按 hub 共享把块排成链/环序。"""
    if len(blocks) <= 1:
        return blocks
    from collections import defaultdict
    adj_b = defaultdict(list)
    for i, (u, w, _) in enumerate(blocks):
        adj_b[u].append(i); adj_b[w].append(i)
    # 找端点（链）或任起点（环）
    deg_hub = {h: len(bs) for h, bs in adj_b.items()}
    start_block = None
    if not ring:
        for h, d in deg_hub.items():
            if d == 1:
                start_block = adj_b[h][0]
                break
    if start_block is None:
        start_block = 0
    ordered = [start_block]
    used = {start_block}
    cur_hubs = set(blocks[start_block][:2])
    while len(ordered) < len(blocks):
        found = False
        for i, (u, w, _) in enumerate(blocks):
            if i in used: continue
            if u in cur_hubs or w in cur_hubs:
                ordered.append(i); used.add(i)
                cur_hubs = ({u, w} - (cur_hubs & {u, w})) | (cur_hubs & {u, w})
                cur_hubs = {u, w}
                found = True
                break
        if not found:
            break
    return [blocks[i] for i in ordered]


if __name__ == "__main__":
    # 验证: k=1 (单块 K23), k=2 链, k=3 环 vs brute_force_Z_E0 (n<=10)
    from decycling.statphys.cavity import brute_force_Z_E0
    for (k, ring) in ((1, False), (2, False), (2, True)):
        if ring:
            n, adj, _ = build_k23_ring(k)
            zdp = z_k23_ring_dp(k, 2.0)
        else:
            n, adj, _ = build_k23_chain(k)
            zdp = z_k23_chain_dp(k, 2.0)
        if n <= 10:
            zb, _ = brute_force_Z_E0(adj, beta=2.0)
            ok = abs(zb - zdp) < 1e-9*max(zb, 1)
            print(f"k={k} ring={ring} n={n}: brute={zb:.6f} dp={zdp:.6f} {'OK' if ok else 'FAIL'}")
        else:
            print(f"k={k} ring={ring} n={n}: dp={zdp:.6f} (brute skipped)")
