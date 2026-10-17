# -*- coding: utf-8 -*-
"""R806: 退火最优伪森林的单环分量剖面（conj:pfsmallgap 的 EGF 新观测量）.

问题：一阶矩倾斜系综（CM(d) 上规模 k 的诱导伪森林，权 = 配对因子）中，
单环分量数 υ 的期望是 O(1) 还是 Θ(n)？

数学：伪森林 = 树分量（e=v−1）∪ 单环分量（e=v）。固定 (k,e) 时
τ = k−e 为树分量数（由 T̃^{k−e}/(k−e)! 生成），υ 自由（由 exp(Ũ) 生成）。
加 fugacity s：G_s(w) = exp(s·Ũ(w))，递推 n·G_n = s·Σ_i (i·u_i)·G_{n−i}；
  E[υ | k,e] = [w^k](A_e·Ũ·G) / [w^k](A_e·G)，A_e = T̃^{k−e}/(k−e)!，
  其中 Ũ·G 的系数 G̃_n = Σ_i u_i·G_{n−i}。
加权：E[υ | k] = Σ_e P(e|k)·E[υ|k,e]，P(e|k) ∝ N0[k,e]·pairing(k,e)。

判据意义：E[υ] = O(1) ⟹ 一阶矩机制下"近最优伪森林有 O(1) 个环"，
 conj:pfsmallgap（正则侧）获得机制 + φ−E₀ ≤ υ 可量化；
E[υ] = Θ(n) ⟹ 机制失败，须换路。

用法: python research/bounds/pf_unicyclic_profile.py [--d 4,5,6] [--K 300]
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
    NEG, build_tables, conv_log, lfact, lfalling, plant_coeffs)


def fugacity_tables(d, K, s=1.0, forest_only=False):
    """返回 (t, G_s, Gtil_s)：G_s = exp(s·Ũ) 的对数系数；G̃_s = s·Ũ·G_s."""
    p = plant_coeffs(d, K)
    powP = np.full((K + 1, K + 1), NEG)
    powP[0, 0] = 0.0
    for j in range(1, K + 1):
        powP[j] = conv_log(powP[j - 1], p)[: K + 1]

    def D_row(c):
        js = np.arange(0, min(c, K) + 1)
        if len(js) == 0:
            row = np.full(K + 1, NEG); row[0] = 0.0; return row
        lb = np.array([math.lgamma(c + 1) - math.lgamma(j + 1)
                       - math.lgamma(c - j + 1) for j in js])
        mat = lb[:, None] + powP[js, :]
        with np.errstate(invalid="ignore"):
            return np.logaddexp.reduce(mat, axis=0)

    Dd = D_row(d)
    D2 = D_row(2 * d - 2)
    ld2 = 2.0 * math.log(d)
    t = np.full(K + 1, NEG)
    t[1] = 0.0
    for m in range(2, K + 1):
        a = Dd[m - 1]
        b = D2[m - 2] + ld2 - math.log(2)
        t[m] = a + math.log(-np.expm1(b - a)) if a > b else NEG
    if forest_only:
        return t, None, None
    d2 = d * (d - 1)
    Drows = {l: D_row(l * (d - 2)) for l in range(3, K + 1)}
    lterm = {l: l * math.log(d2) - math.log(2 * l) for l in range(3, K + 1)}
    u = np.full(K + 1, NEG)
    for m in range(3, K + 1):
        terms = [lterm[l] + Drows[l][m - l] for l in range(3, m + 1)
                 if np.isfinite(Drows[l][m - l])]
        if terms:
            arr = np.array(terms)
            u[m] = arr.max() + math.log(np.exp(arr - arr.max()).sum())
    # G_s 递推: n G_n = s Σ_{i≤n} i·u_i·G_{n−i}（log 域）
    lG = np.full(K + 1, NEG); lG[0] = 0.0
    iu = np.full(K + 1, NEG)
    for i in range(1, K + 1):
        if np.isfinite(u[i]):
            iu[i] = u[i] + math.log(i) + math.log(s)
    for n in range(1, K + 1):
        cand = iu[1:n + 1] + lG[n - 1::-1][:n]
        fin = np.isfinite(cand)
        if fin.any():
            c = cand[fin]
            lG[n] = c.max() + math.log(np.exp(c - c.max()).sum()) - math.log(n)
    # G̃ = s·Ũ·G_s: G̃_n = Σ_i u_i·G_{n−i}（不除 n，直接卷积）
    cand = np.full(K + 1, NEG)
    # 卷积 u * lG（log 域 Toeplitz）
    Gt = conv_log(u, lG)[: K + 1]
    with np.errstate(invalid="ignore"):
        Gt = np.where(np.isfinite(Gt), Gt + math.log(s), NEG)
    return t, lG, Gt


def profile_at_k(d, K, k, forest_frac=None):
    """E[υ | k]（fugacity 导数法）与 P(e|k) 鞍点权重."""
    t, lG, Gt = fugacity_tables(d, K)
    # A[:, τ] = ln[w^k] T̃^τ/τ!（对 τ = k−e）
    A = np.full((K + 1, K + 1), NEG)
    A[0, 0] = 0.0
    prev = np.full(K + 1, NEG); prev[0] = 0.0
    for tt in range(1, K + 1):
        cur = conv_log(prev, t)[: K + 1] - math.log(tt)
        A[:, tt] = cur
        prev = cur
    N0 = np.full(K + 1, NEG)   # ln [w^k] A_τ·G（τ 索引）
    N1 = np.full(K + 1, NEG)   # ln [w^k] A_τ·Ũ·G
    for tt in range(K + 1):
        c0 = conv_log(A[:, tt], lG)[: K + 1]
        c1 = conv_log(A[:, tt], Gt)[: K + 1]
        if np.isfinite(c0[k]):
            N0[tt] = c0[k]
        if np.isfinite(c1[k]):
            N1[tt] = c1[k]
    # P(e|k) ∝ exp(N0[τ])·pairing(τ)，τ = k−e
    lfk = math.lgamma(k + 1)
    n = k / 1.0  # pairing 因子在比例中消去 n 依赖？不——pairing 依赖 n。
    # 严格做法：固定 n = k/alpha；此处对固定 k 报告 N0 比值（n 只进入 pairing，
    # 对 e 单调 ⟹ 鞍点位置由 alpha 决定）。为了自洽，这里同时返回
    # "纯 EGF 权"与"含 pairing 权"两种 P(e|k)（pairing 用 n = k/alpha_target）。
    taus = np.arange(0, K + 1)
    w_egf = np.full(K + 1, NEG)
    fin = np.isfinite(N0)
    mx = N0[fin].max()
    w_egf[fin] = N0[fin] - mx
    # E[υ|k,e] 的对数比
    ratio = np.where(np.isfinite(N0) & np.isfinite(N1), N1 - N0, NEG)
    return dict(k=k, tau_grid=taus, N0=N0, ratio=ratio, w_egf=w_egf)


def combine_with_pairing(d, prof, alpha, N0tab=None):
    """给定 alpha（n = k/alpha），pairing 权 = (d(n−k))_{dk−2e}·lfact(...)/(dn/2)"""
    k = prof["k"]
    n = k / alpha
    dn, dk = d * n, d * k
    lden = lfact(dn / 2.0)
    w = np.full(len(prof["N0"]), NEG)
    for tt in range(len(w)):
        e = k - tt
        if e < 0 or not np.isfinite(prof["N0"][tt]):
            continue
        cross = dk - 2 * e
        if cross < 0 or cross > d * (n - k):
            continue
        pw = (prof["N0"][tt] + lfalling(d * (n - k), cross)
              + lfact((d * (n - k) - cross) / 2.0) - lden)
        w[tt] = pw
    fin = np.isfinite(w)
    if not fin.any():
        return None
    w = w - w[fin].max()
    p = np.exp(w)
    p /= p.sum()
    ratio = np.where(np.isfinite(prof["ratio"]), prof["ratio"], 0.0)
    ok = fin & np.isfinite(prof["ratio"])
    Ev = float((p * np.where(ok, np.exp(np.where(ok, prof["ratio"], 0.0)), 0.0)).sum())
    # 误差：忽略 ratio=−inf 的格点质量
    mass_ok = float(p[ok].sum())
    return dict(alpha=alpha, E_v=Ev, mass_ok=mass_ok,
                tau_star=int(np.argmax(p)), p_at_tau_star=float(p.max()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", default="4,5,6,8,10")
    ap.add_argument("--K", type=int, default=300)
    args = ap.parse_args()
    ds = [int(x) for x in args.d.split(",")]
    K = args.K
    # b(d) 权威表（R406/R433/R639-R649）→ α₁ = 1−b
    b_tab = {3: 0.24999, 4: 0.33333, 5: 0.37844, 6: 0.42262, 7: 0.46002,
             8: 0.49190, 9: 0.51949, 10: 0.54365}
    out = {"K": K, "d_list": ds, "rows": []}
    for d in ds:
        alpha1 = 1.0 - b_tab[d]
        k = min(K - 2, max(60, int(alpha1 * 400)))
        prof = profile_at_k(d, K, k)
        row = {"d": d, "alpha1": alpha1, "k": k}
        for label, al in [("at_threshold", alpha1),
                          ("minus1pct", alpha1 * 0.99),
                          ("minus5pct", alpha1 * 0.95)]:
            r = combine_with_pairing(d, prof, al)
            row[label] = None if r is None else r
            if r:
                print(f"d={d} α={al:.4f}: E[υ|k]={r['E_v']:.3f} "
                      f"(mass_ok={r['mass_ok']:.3f}, τ*={r['tau_star']})",
                      flush=True)
        out["rows"].append(row)
    p = _out("firstmoment", "pf_unicyclic_profile.json")
    Path(p).write_text(json.dumps(out, indent=1, ensure_ascii=False,
                                  default=float), encoding="utf-8")
    print("->", p)


if __name__ == "__main__":
    main()
