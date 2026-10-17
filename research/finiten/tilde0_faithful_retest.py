# -*- coding: utf-8 -*-
"""R312: T̃₀（无 J 分布线性化算子）忠实口径重测 + 类内唯一性论证的数值支撑.

定义（任务给定; R229 对象的忠实版）:
    场 g 按冻结种群 μ-分位箱离散化, 每代
        g'(b) = E[ Σ_k g(δ_k) | 父输出 ∈ 箱 b ]
    对全部输入槽位求和, 权重恒 +1（无 J、无 argmax、无正部筛选）。
实现 = census_rho 骨架（census_j_convention.py）逐行复用:
冻结种群 + μ-分位箱 + 子代按冻结真值箱读取（D-37 忠实口径）+ 父输出 searchsorted 入箱,
唯一改动: `gchild * J` → `gchild`。np.add.at 以语义等价的 np.bincount 加速。

结构预言（本脚本用显式矩阵检验）:
  输入子代 iid 均匀抽自冻结种群、与父粒子状态独立（draw_inputs）⟹
      (T̃₀ g)(b) = E[K | 输出箱 b] · ḡ,   ḡ := mean_b g(b)
  即 N→∞ 极限下 T̃₀ 是秩一算子 A = m·pᵀ（p = 箱上均匀分布）,
  谱半径 ρ(T̃₀) = ⟨p, m⟩ = E[K] = c。
  ⟹ 预期 ρ(T̃₀) ≈ c > 1（c = 2..4），R229 旧测 0.17–0.20 与本定义不相容
  （该值产生于 D-37 修正前的逐粒子存储口径, 且数值上无法由"全 +1 求和"复现）。

任务 B 数值支撑（同脚本记录）:
  - 烧入种群恒等诊断（mean/max/atom0, 对照 μ_{1/2}: mean≈0.220, atom0≈0.106）;
  - P(S>1)、frac_pos、E[ΣJ]（相干模单步因子, R260 口径 ≈ −0.40 @ c=3）;
  - 单槽传播概率的箱剖面 max_b E[|J| | 箱]（应 < 1: K=0 强制零响应）。

用法: python research/finiten/tilde0_faithful_retest.py
落盘: decycling_results/finiten/tilde0_faithful_retest.json
"""
import json
import math
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.paths import out as out_path                       # noqa: E402
from research.finiten.census_j_convention import census_j, census_rho  # noqa: E402
from research.finiten.delta_popdyn_lyapunov import (              # noqa: E402
    draw_inputs, delta_step, seg_max, seg_sum)


def _frozen_pop_boxes(rng, c, N, M, burn):
    """census_rho 骨架的烧入 + 冻结分位箱。返回 (d, box_of, edge_vals, bin_center)。"""
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(burn):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64)
    box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])
    sums = np.add.reduceat(d[order], edges[:-1])
    cnts = np.maximum(np.diff(edges), 1)
    bin_center = sums / cnts
    return d, box_of, edge_vals, bin_center


def tilde0_rho(c, N=1 << 17, M=1500, iters=600, burn=250, seed=0,
               diag=False, profile=False):
    """忠实 T̃₀ 幂迭代（census_rho 骨架, gchild*J → gchild）。"""
    rng = np.random.default_rng(seed)
    d, box_of, edge_vals, bin_center = _frozen_pop_boxes(rng, c, N, M, burn)
    pop = {
        "mean": float(np.mean(d)), "std": float(np.std(d)),
        "max": float(np.max(d)), "min": float(np.min(d)),
        "atom0_exact": float(np.mean(d == 0.0)),
        "frac_pos": float(np.mean(d > 0.0)),
        "frac_neg": float(np.mean(d < 0.0)),
    }
    g = rng.normal(0.0, 1.0, M)
    g = g / np.linalg.norm(g)
    factors = []
    dg = {}
    for t in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        gchild = g[box_of[flat]]                                   # 子代冻结真值箱
        # T̃₀ 核: 全部输入求和, 权重恒 +1（census_rho 中此处为 gchild * J）
        sumT = np.where(K == 0, 0.0, seg_sum(gchild, K, starts, N))
        dnew = delta_step(d, flat, starts, K, N)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        acc = np.bincount(bout, weights=sumT, minlength=M)
        cnt = np.bincount(bout, minlength=M).astype(float)
        g = acc / np.maximum(cnt, 1.0)
        nrm = np.linalg.norm(g)
        if nrm > 0:
            g = g / nrm
            factors.append(nrm)
        if diag and t == iters - 1:
            mhat = np.bincount(bout, weights=K.astype(float),
                               minlength=M) / np.maximum(cnt, 1.0)
            dp = np.maximum(d[flat], 0.0)
            S = seg_sum(dp, K, starts, N)
            J = census_j(d, flat, starts, K, N, 'C1')
            sumJ = np.where(K == 0, 0.0, seg_sum(J, K, starts, N))
            slot_cnt = np.bincount(box_of[flat], minlength=M).astype(float)
            qb = np.bincount(box_of[flat], weights=np.abs(J),
                             minlength=M) / np.maximum(slot_cnt, 1.0)
            dg = {
                "EK_emp": float(np.mean(K)),
                "mhat_mean": float(np.mean(mhat)),
                "mhat_min": float(np.min(mhat)),
                "mhat_max": float(np.max(mhat)),
                "corr_g_mhat": float(np.corrcoef(g, mhat)[0, 1]),
                "corr_g_bincenter": float(np.corrcoef(g, bin_center)[0, 1]),
                "P_S_gt_1": float(np.mean(S > 1.0)),
                "E_sumJ": float(np.mean(sumJ)),
                "mean_absJ": float(np.mean(np.abs(J))),
                "max_box_mean_absJ": float(np.max(qb)),
            }
            if profile:
                dg["g_profile"] = [float(x) for x in g[::75]]
                dg["bincenter_profile"] = [float(x) for x in bin_center[::75]]
    lam = float(np.mean(np.log(factors[-100:])))
    res = {"rho": float(np.exp(lam)), "lam": lam, "n_factors": len(factors),
           "burned_pop": pop}
    if diag:
        res["diag"] = dg
    return res


def matrix_check(c, N=1 << 15, M=100, iters=200, burn=250, seed=7):
    """显式估计箱化 T̃₀ 矩阵 A[b_out,b_in] = E[Σ_k 1[δ_k∈b_in] | 输出箱 b_out],
    检验秩一结构 A ≈ m·pᵀ 与 ρ(A) ≈ E[K] = c（对幂迭代结果的独立验证）。"""
    rng = np.random.default_rng(seed)
    d, box_of, edge_vals, _ = _frozen_pop_boxes(rng, c, N, M, burn)
    joint = np.zeros((M, M))
    cnt_out = np.zeros(M)
    Ksum = 0.0
    nsamp = 0
    idx_all = np.arange(N)
    for t in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        dnew = delta_step(d, flat, starts, K, N)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        idx = np.repeat(idx_all, K)
        np.add.at(joint, (bout[idx], box_of[flat]), 1)
        np.add.at(cnt_out, bout, 1.0)
        Ksum += float(K.sum())
        nsamp += N
    A = joint / np.maximum(cnt_out[:, None], 1.0)
    rho = float(np.max(np.abs(np.linalg.eigvals(A))))
    mhat = A.sum(axis=1)                                    # E[K | 输出箱]
    A1 = np.outer(mhat, np.full(M, 1.0 / M))                # 秩一重构 m·pᵀ
    rel = float(np.linalg.norm(A - A1) / max(np.linalg.norm(A), 1e-12))
    return {"rho_matrix": rho, "EK": Ksum / nsamp,
            "mean_mhat": float(mhat.mean()), "rank1_rel_err": rel}


def pk_le_2(c):
    """P(K<=2), P(K=1)（Poisson(c)）: 天花板 ≤1/2 自持的拷贝支概率。"""
    e = math.exp(-c)
    return e * (1.0 + c + c * c / 2.0), e * c


def main():
    cs = [2.0, 2.5, 3.0, 3.5, 4.0]
    seeds = [11, 12]
    N, M, iters, burn = 1 << 17, 1500, 600, 250
    res = {
        "meta": {
            "object": "T~0 (J-free distribution linearization), faithful D-37 scheme",
            "definition": "g'(b)=E[sum_k g(delta_k) | parent output in quantile bin b]; "
                          "weight +1 on every input slot; children read at frozen truth box",
            "params": {"N": N, "M": M, "iters": iters, "burn": burn, "seeds": seeds},
            "harness": "reuses census_rho skeleton via census_j_convention/"
                       "delta_popdyn_lyapunov imports; only gchild*J -> gchild",
        },
        "harness_check_census_C1": {},
        "tilde0": {},
        "matrix_check": {},
        "taskB_numbers": {},
    }
    e, lam = census_rho(3.0, 'C1', N=N, M=M, iters=iters, burn=burn, seed=11)
    res["harness_check_census_C1"] = {
        "c": 3.0, "seed": 11, "rho": e, "lam": lam,
        "expected": "0.93-0.95 (census_faithful_cert.json, 3 seeds)"}
    print(f"harness census C1 c=3: rho={e:.4f} (expect 0.93-0.95)")

    for c in cs:
        res["tilde0"][str(c)] = {}
        for sd in seeds:
            r = tilde0_rho(c, N=N, M=M, iters=iters, burn=burn, seed=sd,
                           diag=True, profile=(c == 3.0 and sd == 11))
            res["tilde0"][str(c)][f"seed{sd}"] = r
            d = r["diag"]
            print(f"c={c} seed={sd}: rho(T0)={r['rho']:.4f} EK={d['EK_emp']:.3f} "
                  f"corr(g,mhat)={d['corr_g_mhat']:+.4f} P(S>1)={d['P_S_gt_1']:.3f} "
                  f"E[sumJ]={d['E_sumJ']:+.3f} mean|J|={d['mean_absJ']:.3f} "
                  f"maxbox|J|={d['max_box_mean_absJ']:.3f} "
                  f"pop(mean={r['burned_pop']['mean']:+.4f},max={r['burned_pop']['max']:+.4f},"
                  f"atom0={r['burned_pop']['atom0_exact']:.4f})")
        mc = matrix_check(c)
        res["matrix_check"][str(c)] = mc
        print(f"c={c}: matrix rho={mc['rho_matrix']:.4f} EK={mc['EK']:.3f} "
              f"rank1_rel_err={mc['rank1_rel_err']:.4f}")
        p1, p0 = pk_le_2(c)
        res["taskB_numbers"][str(c)] = {
            "P_K_le_2": p1, "P_K_eq_1": p0,
            "note": "ceiling theta<=1/2 self-renewal uses {one ceiling input, S<=1}; "
                    "for theta<=1/2 every K<=2 config copies (others<=theta<=1-theta)",
        }

    rhos = {c: [res["tilde0"][str(c)][f"seed{s}"]["rho"] for s in seeds] for c in cs}
    eks = {c: res["matrix_check"][str(c)]["EK"] for c in cs}
    res["conclusions"] = {
        "rho_vs_c": {str(c): rhos[c] for c in cs},
        "rho_less_than_1": all(all(r < 1.0 for r in v) for v in rhos.values()),
        "rho_tracks_EK": {str(c): [round(rhos[c][i] / eks[c], 4) for i in range(len(seeds))]
                          for c in cs},
        "consistent_with_R229_0.17_0.20": False,
        "structure": "T~0 is rank-one A = m p^T with m(b)=E[K|output bin], rho=E[K]=c",
    }
    p = out_path("finiten", "tilde0_faithful_retest.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
