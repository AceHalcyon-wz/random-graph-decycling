# -*- coding: utf-8 -*-
"""R813: ℓ-分辨的单环分量剖面 E[υ_ℓ | κ]（SSC 可和性的直接输入）.

u_m = Σ_{ℓ=3..m} u_{m,ℓ}，u_{m,ℓ} = ((d)_2)^ℓ/(2ℓ)·D_{ℓ(d−2)}(m−ℓ)
（ℓ-环核 + 悬挂树，R346 机器内已分解）。定义 Ũ_ℓ(w) = Σ_m u_{m,ℓ} w^m，
则倾斜系综中
    E[υ_ℓ | k] = [w^k](A_τ·Ũ_ℓ·G) / [w^k](A_τ·G)，
其中 G = exp(Ũ)（全单环 fugacity=1）。

SSC 判据联系：宿主 ℓ-环数 E[N_ℓ] = (d−1)^ℓ/(2ℓ) 指数增长 ⟹
planted-cycle 效应 Δ_ℓ 须衰减快于 (d−1)^{−ℓ/2} 才可和。E[υ_ℓ] 的
ℓ-衰减率直接给出该判据的数值形态。

用法: python research/bounds/pf_cycle_length_profile.py [--d 4] [--K 320]
落盘: decycling_results/firstmoment/pf_cycle_length_profile.json
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from decycling.paths import out as _out  # noqa: E402
from research.bounds.pseudoforest_firstmoment import (  # noqa: E402
    NEG, conv_log, plant_coeffs)


def build_u_resolved(d, K, LMAX):
    """u_resolved[l][m] = ln u_{m,ℓ}（ℓ=0 空行占位；l>=3 有效）。"""
    p = plant_coeffs(d, K)
    powP = np.full((K + 1, K + 1), NEG)
    powP[0, 0] = 0.0
    for j in range(1, K + 1):
        powP[j] = conv_log(powP[j - 1], p)[: K + 1]

    def D_row(crow):
        js = np.arange(0, min(crow, K) + 1)
        if len(js) == 0:
            row = np.full(K + 1, NEG); row[0] = 0.0; return row
        lb = np.array([math.lgamma(crow + 1) - math.lgamma(j + 1)
                       - math.lgamma(crow - j + 1) for j in js])
        mat = lb[:, None] + powP[js, :]
        with np.errstate(invalid="ignore"):
            return np.logaddexp.reduce(mat, axis=0)

    d2 = d * (d - 1)
    l2 = math.log(d2)
    u_res = {}
    for l in range(3, LMAX + 1):
        Dl = D_row(l * (d - 2))
        col = np.full(K + 1, NEG)
        for m in range(l, K + 1):
            if np.isfinite(Dl[m - l]):
                col[m] = l * l2 - math.log(2 * l) + Dl[m - l]
        u_res[l] = col
    return u_res


def fugacity_G(d, K, u_res):
    """G = exp(Ũ) 的对数系数（全 ℓ 求和的 u）。"""
    u = np.full(K + 1, NEG)
    cols = list(u_res.values())
    for m in range(3, K + 1):
        terms = [c[m] for c in cols if m < len(c) and np.isfinite(c[m])]
        if terms:
            arr = np.array(terms)
            u[m] = arr.max() + math.log(np.exp(arr - arr.max()).sum())
    lG = np.full(K + 1, NEG)
    lG[0] = 0.0
    iu = np.full(K + 1, NEG)
    for i in range(1, K + 1):
        if np.isfinite(u[i]):
            iu[i] = u[i] + math.log(i)
    for n in range(1, K + 1):
        cand = iu[1:n + 1] + lG[n - 1::-1][:n]
        fin = np.isfinite(cand)
        if fin.any():
            c = cand[fin]
            lG[n] = c.max() + math.log(np.exp(c - c.max()).sum()) - math.log(n)
    return lG


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, default=4)
    ap.add_argument("--K", type=int, default=320)
    ap.add_argument("--LMAX", type=int, default=24)
    args = ap.parse_args()
    d, K, LMAX = args.d, args.K, args.LMAX
    b = {3: 0.24999, 4: 0.33333, 5: 0.37844, 6: 0.42262}.get(d, 0.33333)
    alpha1 = 1.0 - b

    u_res = build_u_resolved(d, K, LMAX)
    lG = fugacity_G(d, K, u_res)
    # T̃ 树列
    from research.bounds.pseudoforest_firstmoment import build_tables
    t, _u_full = build_tables(d, K)

    out = {"d": d, "alpha1": alpha1, "K": K, "rows": []}
    for kap in (alpha1 * 0.95, alpha1 * 0.99, alpha1):
        k = min(K - 4, max(80, int(kap * K * 1.3)))
        # A_τ 列（τ = k − e，阈值附近 τ 分布由 N0 主导；此处用 τ 遍历的
        # 简化版：对每个 τ 计算 conv(A_τ, G) 与 conv(A_τ, Ũ_ℓ·G)）
        A = np.full((K + 1, K + 1), NEG)
        A[0, 0] = 0.0
        prev = np.full(K + 1, NEG); prev[0] = 0.0
        for tt in range(1, K + 1):
            cur = conv_log(prev, t)[: K + 1] - math.log(tt)
            A[:, tt] = cur
            prev = cur
        # N0[τ] 与 E[υ_ℓ | τ] 的分母/分子
        N0 = np.full(K + 1, NEG)
        num = {l: np.full(K + 1, NEG) for l in range(3, LMAX + 1)}
        for tt in range(0, K + 1):
            c0 = conv_log(A[:, tt], lG)[: K + 1]
            if np.isfinite(c0[k]):
                N0[tt] = c0[k]
                for l in range(3, LMAX + 1):
                    c1 = conv_log(A[:, tt], conv_log(u_res[l], lG)[: K + 1])[: K + 1]
                    if np.isfinite(c1[k]):
                        num[l][tt] = c1[k]
        # 加权（pairing 由 R806 combine 的形态：此处用 N0 权近似 + 报告
        # 阈值附近 τ* 邻域的质量主导行为——pairing 修正对小比率影响 O(1/k)）
        fin = np.isfinite(N0)
        if not fin.any():
            continue
        w = N0 - N0[fin].max()
        pw = np.exp(w)
        pw /= pw.sum()
        prof = {}
        for l in range(3, LMAX + 1):
            ok = fin & np.isfinite(num[l])
            if not ok.any():
                prof[l] = 0.0
                continue
            ratio = np.zeros(K + 1)
            ratio[ok] = np.exp(num[l][ok] - N0[ok])
            prof[l] = float((pw * ratio).sum())
        tot = sum(prof.values())
        out["rows"].append({"kappa": kap, "k": k, "E_u_total": tot,
                            "profile": prof})
        top = sorted(prof.items(), key=lambda x: -x[1])[:6]
        print(f"d={d} κ={kap:.4f} k={k}: E[υ]={tot:.3f} | topℓ: "
              + ", ".join(f"ℓ={l}:{v:.3f}" for l, v in top), flush=True)
        # 衰减率估计：E[υ_ℓ] ~ ρ^ℓ 的 ρ
        ls = np.array([l for l, v in prof.items() if v > 1e-6])
        vs = np.array([prof[l] for l in ls])
        if len(ls) > 4:
            Afit = np.polyfit(ls, np.log(vs), 1)
            rho = math.exp(Afit[0])
            # SSC 判据（R813 修正）：Δ_ℓ = E[υ_ℓ]/λ_ℓ（逐比标 cycle 效应），
            # Σ λ_ℓ Δ_ℓ² = Σ E[υ_ℓ]²/λ_ℓ 收敛 ⟺ ρ < sqrt(d−1)
            print(f"   对数斜率 = {Afit[0]:.4f} ⟹ ρ = {rho:.4f}"
                  f"（SSC 判据需 ρ < sqrt(d−1) = {math.sqrt(d-1):.4f}："
                  f"{'PASS' if rho < math.sqrt(d-1) else 'FAIL'}）",
                  flush=True)
    p = _out("firstmoment", f"pf_cycle_length_profile_d{d}.json")
    Path(p).write_text(json.dumps(out, indent=1, ensure_ascii=False,
                                  default=float), encoding="utf-8")
    print("->", p)


if __name__ == "__main__":
    main()
