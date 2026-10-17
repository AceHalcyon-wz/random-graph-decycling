# -*- coding: utf-8 -*-
"""R804: ER 2-核 operational 不动点的 argmin 严格性普查（L1 tropical 可解析性判据）

L1-T（tropical 恒等式 gap = Σ_Eulerian ∏s(F)，正项）的证明入口 = 固定点的
"角点正则性"：若不动点处全部 min/max 运算的 argmin 唯一（间隙有界离 0），
则 min-sum 不动点方程在有序域（Puiseux/tropical）中有唯一解析扰动解，
二阶曲率张量可显式计算 ⟹ L1-T 化为曲率恒等式（可证对象）。
若平局（gap=0）以 Θ(n) 速率出现 ⟹ 角点性失败，L1-T 需先处理平局结构
（R305 连续族缺口的实例级版本）。

测量对象（(γ,ρ) 口径，与 loopy_vectorized 逐项对应；(γ,ρ) 是 (B,C) 的
连续可逆重参数化，"tie/无 tie"在两口径下不变，gap 数值有规范依赖）：
  (a) W = min(1, M, M−m*)：三候选排序后第二名−第一名；
  (b) m_k = min(γ_k, ρ_k)（每个更新槽输入）：|γ_k − ρ_k|；
  (c) m* = max{m_k : γ_k>0}（每段）：top − second（含"恰一个合格"情形 = 记 inf）；
  (d) f̂_v = min(1, M_v, M_v−m*_v)：三候选 gap；
  (e) f̂_ij = min(γi+γj, m_j[γi>0], m_i[γj>0])：候选 gap（inf 支剔除）；
  (f) 离散开关：γ=0 精确占比、γ∈(0,1e-6) 占比（W=1 的"不可见"规范位）。

判据输出：各 op 的 tie 率（gap<1e-9 / <1e-6 / <0.01）、gap 分位数（1%/50%/99%）。

用法: python research/finiten/strict_corner_probe.py [c] [ns 逗号] [ninst] [seeds]
落盘: decycling_results/finiten/strict_corner_probe.json
"""
import sys
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out as out_path  # noqa: E402
from research.finiten.pf_relax_gap import er_graph, two_core  # noqa: E402
from research.finiten.loopy_vectorized import (  # noqa: E402
    LoopyStructure, loopy_vec, _seg_sum, _seg_max)


def gap3(a, b, c):
    """三候选的最小间隙（第二名 − 第一名），含 inf。"""
    x = np.sort(np.stack([a, b, c]), axis=0)
    return x[1] - x[0]


def seg_top2_gap(m, mask, us):
    """段内合格 m_k 的 top−second；恰一个合格 ⟹ +inf；零合格 ⟹ nan（记 inf）。"""
    mm = np.where(mask, m, -np.inf)
    top = _seg_max(mm, us)
    # second: 把 top 抹掉后重新 reduceat 需要逐段——用分位数技巧：对每段排序不可向量化，
    # 用 (top − 次大) 的近似：把 mm 与 (mm − 极大惩罚) 比较不通用；这里用两次 reduceat：
    # second ≥ max over (非 argmax 元素)。向量化实现：对每段，second = max(min(mm, top−δ))
    # 不精确。改为：second = seg_max of mm where mm < top（逐元素把 ≥top 的置 −inf）。
    seg_len = np.diff(us)
    top_rep = np.repeat(top, seg_len)          # 逐槽展开到 flat 维
    below = np.where(mm < top_rep - 1e-15, mm, -np.inf)
    second = _seg_max(below, us)
    second = np.where(np.isfinite(second), second, np.inf)
    gap = np.where(np.isfinite(second), top - second, np.inf)
    gap = np.where(np.isfinite(top), gap, np.inf)   # 零合格段
    return top, second, gap


def probe_instance(adj, seeds):
    struct = LoopyStructure(adj)
    best = np.inf
    bg = br = None
    for s in range(seeds):
        tb, diff, niter, gam, rho = loopy_vec(struct, seed=1000 + s, damp=0.5,
                                              iters=40000, tol=1e-12)
        if diff < 1e-8 and tb < best:
            best, bg, br = tb, gam, rho
    if bg is None:
        return None
    us, uf, vs, vf = struct.u_start, struct.u_flat, struct.v_start, struct.v_flat
    e_pair = struct.e_pair
    gam, rho = bg, br
    out = {'thetaB': round(best, 6), 'n_core': struct.n}
    # (a) W 三候选 gap（更新槽）
    m_u = np.minimum(gam[uf], rho[uf])
    M_u = _seg_sum(m_u, us)
    mask_u = gam[uf] > 0.0
    mstar_u = _seg_max(np.where(mask_u, m_u, -np.inf), us)
    mstar_u = np.where(np.isfinite(mstar_u), mstar_u, 0.0)
    gW = gap3(np.full_like(M_u, 1.0), M_u, M_u - mstar_u)
    out['W_gap_q'] = [round(float(np.quantile(gW, q)), 6) for q in (.01, .5, .99)]
    out['W_tie_1e-6'] = round(float(np.mean(gW < 1e-6)), 6)
    out['W_tie_1e-9'] = round(float(np.mean(gW < 1e-9)), 6)
    # (b) m_k = min(γ,ρ) 逐槽 gap
    gk = np.abs(gam[uf] - rho[uf])
    out['mk_gap_q'] = [round(float(np.quantile(gk, q)), 6) for q in (.01, .5, .99)]
    out['mk_tie_1e-6'] = round(float(np.mean(gk < 1e-6)), 6)
    # (c) m* top−second gap
    _, _, gstar = seg_top2_gap(m_u, mask_u, us)
    gstarf = np.where(np.isfinite(gstar), gstar, 1e9)
    out['mstar_gap_q'] = [round(float(np.quantile(gstarf, q)), 6) for q in (.01, .5, .99)]
    out['mstar_tie_1e-6'] = round(float(np.mean(gstarf < 1e-6)), 6)
    # (d) f̂_v 三候选 gap
    mv = np.minimum(gam[vf], rho[vf])
    Mv = _seg_sum(mv, vs)
    maskv = gam[vf] > 0.0
    mstarv = _seg_max(np.where(maskv, mv, -np.inf), vs)
    mstarv = np.where(np.isfinite(mstarv), mstarv, 0.0)
    gv = gap3(np.full_like(Mv, 1.0), Mv, Mv - mstarv)
    out['fv_gap_q'] = [round(float(np.quantile(gv, q)), 6) for q in (.01, .5, .99)]
    out['fv_tie_1e-6'] = round(float(np.mean(gv < 1e-6)), 6)
    # (e) f̂_ij 候选 gap（剔除 inf 支）
    gi = gam[[p[0] for p in e_pair]]
    gj = gam[[p[1] for p in e_pair]]
    mi = np.minimum(gi, rho[[p[0] for p in e_pair]])
    mj = np.minimum(gj, rho[[p[1] for p in e_pair]])
    t1 = gi + gj
    t2 = np.where(gi > 0.0, mj, np.inf)
    t3 = np.where(gj > 0.0, mi, np.inf)
    cand = np.sort(np.stack([t1, t2, t3]), axis=0)
    fin1 = cand[0]
    nxt = np.where(np.isfinite(cand[1]), cand[1], np.inf)
    ge = nxt - fin1
    gef = np.where(np.isfinite(ge), ge, 1e9)
    out['fe_gap_q'] = [round(float(np.quantile(gef, q)), 6) for q in (.01, .5, .99)]
    out['fe_tie_1e-6'] = round(float(np.mean(gef < 1e-6)), 6)
    # (f) γ 的离散开关位
    out['gam_zero_frac'] = round(float(np.mean(gam == 0.0)), 6)
    out['gam_small_frac'] = round(float(np.mean((gam > 0.0) & (gam < 1e-6))), 6)
    out['gam_q'] = [round(float(np.quantile(gam, q)), 6) for q in (.01, .5, .99)]
    # 分数顶点（f̂_v ∈ (1e-9, 1−1e-9)）占比，对照 R442 的 42–57%
    out['frac_vertex_share'] = round(float(np.mean((fv > 1e-9) & (fv < 1 - 1e-9))), 6)
    return out


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    ns = [int(x) for x in (sys.argv[2].split(',') if len(sys.argv) > 2
                           else ['200', '400', '800'])]
    ninst = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    seeds = int(sys.argv[4]) if len(sys.argv) > 4 else 12
    res = {'c': c, 'rows': []}
    for n in ns:
        for inst in range(ninst):
            rng = np.random.default_rng(8040 + n + inst)
            nn, edges = er_graph(n, c, rng)
            nc, sub = two_core(nn, edges)
            adj = [[] for _ in range(nc)]
            for u, v in sub:
                adj[u].append(v)
                adj[v].append(u)
            r = probe_instance(adj, seeds)
            r = dict(r or {}, n=n, inst=inst)
            res['rows'].append(r)
            print(f"n={n} inst={inst}: "
                  + (f"thB={r.get('thetaB')} W_tie={r.get('W_tie_1e-6')} "
                     f"mk_tie={r.get('mk_tie_1e-6')} mstar_tie={r.get('mstar_tie_1e-6')} "
                     f"fv_tie={r.get('fv_tie_1e-6')} fe_tie={r.get('fe_tie_1e-6')} "
                     f"gam0={r.get('gam_zero_frac')} fracv={r.get('frac_vertex_share')}"
                     if r.get('thetaB') is not None else 'no convergence'), flush=True)
    p = Path(out_path('finiten', 'strict_corner_probe.json'))
    p.write_text(json.dumps(res, indent=1), encoding='utf-8')
    print('saved', p)


if __name__ == '__main__':
    main()
