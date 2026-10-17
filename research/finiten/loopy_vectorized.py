# -*- coding: utf-8 -*-
"""R339: 向量化 loopy min-sum（段式归约）+ 与标量参考的验证门。

背景（R338 诊断）：d≥6 正则图的多 seed loopy 扫描中，非收敛（极限环震荡）seed
烧满迭代预算 × 标量 dict 循环 ≈ 20-40 min/seed ⟹ 任务爬行。本脚本把
bethe_upper_bound.loopy_minsum_bethe 的更新与能量公式向量化（消息 = 2×2m 数组、
更新槽 = 头顶点入边去接收方、段和/段最大用 cumsum/reduceat），预计 100-1000×。

语义逐项对照标量版（D-32 纪律：同一模型的两种实现必须能量逐位一致后才可引用）：
  update(i→j): inputs = msg(k→i), k∈∂i∖j; m_k = min(γ,ρ); M = Σm_k;
               m* = max{m_k : γ_k>0}（空 ⟹ 0）; W = min(1, M, M−m*);
               输出 (1−W, M−W)；空输入 ⟹ (1, 0)。
  能量: f̂_v = min(1, M_v, M_v−m*_v)（v 的全部入边）；f̂_ij = min(γ_i+γ_j,
        [m_j if γ_i>0], [m_i if γ_j>0])；θ = Σf̂_v − Σf̂_ij。
  初始化: 与标量版同序（i 升序 × adj[i] 序，各抽两均匀随机数）⟹ 同 seed 同初值。
  阻尼: new ← damp·F(new) + (1−damp)·old（标量版同式）。

用法: python research/finiten/loopy_vectorized.py   （跑验证门 + 演示）
"""
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.paths import out  # noqa: E402


class LoopyStructure:
    """固定图的消息槽结构（一次构建，多次迭代）。"""

    def __init__(self, adj):
        n = len(adj)
        self.n = n
        self.adj = adj
        # 有向边（与标量版 dict 创建同序：i 升序 × adj[i] 序）
        de = []
        for i in range(n):
            for j in adj[i]:
                de.append((i, j))
        self.de = de
        self.nde = len(de)
        self.index = {e: t for t, e in enumerate(de)}
        # 无向边（i<j）及其两个有向 id
        self.uedges = [(i, j) for (i, j) in de if i < j]
        self.e_pair = [(self.index[(i, j)], self.index[(j, i)]) for (i, j) in self.uedges]
        # 顶点入边槽（全部入边，用于 f̂_v）
        v_cnt = np.array([len(adj[i]) for i in range(n)], dtype=np.int64)
        self.v_start = np.concatenate(([0], np.cumsum(v_cnt)))
        vin = np.empty(int(v_cnt.sum()), dtype=np.int64)
        pos = self.v_start[:-1].copy()
        for i in range(n):
            for k in adj[i]:
                vin[pos[i]] = self.index[(k, i)]
                pos[i] += 1
        self.v_flat = vin
        # 更新槽（头顶点入边去接收方，用于 update(i→j)）
        u_cnt = np.array([len(adj[i]) - 1 for i in range(n)], dtype=np.int64)
        # 每条有向边 (i→j) 的槽数 = deg(i) − 1
        e_cnt = np.array([len(adj[i]) - 1 for (i, j) in de], dtype=np.int64)
        self.u_start = np.concatenate(([0], np.cumsum(e_cnt)))
        uflat = np.empty(int(e_cnt.sum()), dtype=np.int64)
        # 顶点 i 的入边序（与标量版 ins = [x for x in adj[i] if x != j] 同集合；
        # 求和/最大值对顺序不敏感到浮点可容级别，验证门以收敛能量为准）
        in_by_v = [None] * n
        pos = self.v_start[:-1].copy()
        for i in range(n):
            in_by_v[i] = []
            for k in adj[i]:
                in_by_v[i].append(self.index[(k, i)])
        p = 0
        for (i, j) in de:
            for t in in_by_v[i]:
                if t != self.index[(j, i)]:
                    uflat[p] = t
                    p += 1
        self.u_flat = uflat
        # 初始化顺序（标量版：i 升序 × adj[i] 序各抽两均匀数）
        self.init_order = [self.index[(i, j)] for i in range(n) for j in adj[i]]

    def init_msgs(self, seed):
        rng = np.random.default_rng(seed)
        msg = {}
        for i in range(self.n):
            for j in self.adj[i]:
                msg[(i, j)] = (rng.random(), rng.random() * 2.0)
        gam = np.empty(self.nde)
        rho = np.empty(self.nde)
        for (i, j), t in self.index.items():
            gam[t], rho[t] = msg[(i, j)]
        return gam, rho


def _seg_sum(x, start):
    cs = np.concatenate(([0.0], np.cumsum(x)))
    return cs[start[1:]] - cs[start[:-1]]


def _seg_max(x, start):
    if len(x) == 0:
        return np.zeros(len(start) - 1)
    out = np.maximum.reduceat(x, start[:-1])
    # 空段（start 相邻相等）的 reduceat 给 x[idx]——此处段均非空由构造保证
    return out


def loopy_vec(struct, seed=0, damp=0.5, iters=20000, tol=1e-12):
    """向量化 loopy min-sum：返回 (θ_B, diff, niter, gam, rho)。"""
    gam, rho = struct.init_msgs(seed)
    us, uf = struct.u_start, struct.u_flat
    vs, vf = struct.v_start, struct.v_flat
    e_pair = struct.e_pair
    diff = np.inf
    niter = 0
    for it in range(iters):
        m = np.minimum(gam[uf], rho[uf])
        M = _seg_sum(m, us)
        mask = gam[uf] > 0.0
        mm = np.where(mask, m, -np.inf)
        mstar = _seg_max(mm, us)
        mstar = np.where(np.isfinite(mstar), mstar, 0.0)
        W = np.minimum(1.0, np.minimum(M, M - mstar))
        ng = 1.0 - W
        nr = M - W
        ng = damp * ng + (1 - damp) * gam
        nr = damp * nr + (1 - damp) * rho
        diff = max(float(np.max(np.abs(ng - gam))), float(np.max(np.abs(nr - rho))))
        gam, rho = ng, nr
        niter = it + 1
        if diff < tol:
            break
    # 能量
    mv = np.minimum(gam[vf], rho[vf])
    Mv = _seg_sum(mv, vs)
    maskv = gam[vf] > 0.0
    mstarv = _seg_max(np.where(maskv, mv, -np.inf), vs)
    mstarv = np.where(np.isfinite(mstarv), mstarv, 0.0)
    fv = np.minimum(1.0, np.minimum(Mv, Mv - mstarv))
    gi = gam[[p[0] for p in e_pair]]
    gj = gam[[p[1] for p in e_pair]]
    mi = np.minimum(gi, rho[[p[0] for p in e_pair]])
    mj = np.minimum(gj, rho[[p[1] for p in e_pair]])
    t1 = gi + gj
    t2 = np.where(gi > 0.0, mj, np.inf)
    t3 = np.where(gj > 0.0, mi, np.inf)
    fe = np.minimum(t1, np.minimum(t2, t3))
    E = float(fv.sum() - fe.sum())
    return E, diff, niter, gam, rho


def main():
    sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
    from research.finiten.bethe_upper_bound import loopy_minsum_bethe
    from research.finiten.k23_chain_family import build_chain
    from research.finiten.chain_gap_rigorous import build_ring

    res = {"validate": [], "speed": []}
    print("== 验证门：向量化 vs 标量（收敛能量逐位）==")
    graphs = {}
    n, a, _ = build_chain(6)
    graphs["chain_k6"] = a
    n, a, _ = build_ring(6)
    graphs["ring_k6"] = a
    rng = np.random.default_rng(7)
    for t in range(6):
        n0 = 14
        edges = [(i, j) for i in range(n0) for j in range(i + 1, n0) if rng.random() < 3.0 / n0]
        adj = [[] for _ in range(n0)]
        for (i, j) in edges:
            adj[i].append(j); adj[j].append(i)
        if all(len(a) >= 1 for a in adj) and sum(len(a) for a in adj) > 0:
            graphs[f"er14_{t}"] = adj
    ok_all = True
    for name, adj in graphs.items():
        st = LoopyStructure(adj)
        for seed in (0, 1):
            th_v, df_v, ni_v, _, _ = loopy_vec(st, seed=seed, damp=0.5, iters=40000, tol=1e-12)
            th_s, df_s, ni_s = loopy_minsum_bethe(adj, seed=seed, damp=0.5, iters=40000, tol=1e-12)
            conv_v = df_v < 1e-9
            conv_s = df_s < 1e-9
            agree = (conv_v == conv_s) and ((not conv_v) or abs(th_v - th_s) < 1e-8)
            res["validate"].append({"graph": name, "seed": seed, "conv_vec": bool(conv_v),
                                    "conv_scalar": bool(conv_s), "theta_vec": th_v,
                                    "theta_scalar": th_s, "agree": bool(agree)})
            if not agree:
                ok_all = False
                print(f"  {name} seed={seed}: vec θ={th_v:.10f} (conv={conv_v}) vs scalar θ={th_s:.10f} (conv={conv_s})  MISMATCH")
    print(f"  验证门：{'全过' if ok_all else '存在 MISMATCH（见上）'}")

    print("== 速度对比（d=6 n=150 单 seed）==")
    from decycling.graphthy.graphs import sample_regular_edges_swap
    rng = np.random.default_rng(11000 + 150)
    us, vs = sample_regular_edges_swap(150, 6, rng)
    adj = [[] for _ in range(150)]
    for u, v in zip(us, vs):
        adj[int(u)].append(int(v)); adj[int(v)].append(int(u))
    st = LoopyStructure(adj)
    import time
    t0 = time.time()
    th_v, df_v, ni_v, _, _ = loopy_vec(st, seed=0, damp=0.5, iters=50000, tol=1e-12)
    t_vec = time.time() - t0
    print(f"  vectorized: {t_vec:.2f}s  iters={ni_v}  diff={df_v:.2e}  θ={th_v:.4f}")
    res["speed"].append({"n": 150, "d": 6, "t_vec_s": t_vec, "iters": ni_v,
                         "converged": bool(df_v < 1e-9), "theta": th_v})

    path = out("finiten", "loopy_vectorized_validation.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, default=float)
    print("落盘:", path)


if __name__ == "__main__":
    import json
    main()
