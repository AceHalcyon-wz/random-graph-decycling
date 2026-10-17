"""R346-R349: 诱导伪森林一阶矩率函数（d-正则配置模型）与族顶定律阈值 alpha_1(d).

数学对象（R346 推导, 见 随机图去环数.md 附录 A R346）:
  E0(G) = min{|S|: G-S 伪森林} >= (m-n)/(d-1)  (确定性边计数界, d = max 度).
  d-正则: E0 >= n(d-2)/(2(d-1)); R297-A 均匀族顶 = 同一常数.
  "族顶定律" (d<=5: E0/n = (d-2)/(2(d-1)))  <=>  边计数界紧.

一阶矩: X_alpha = #{V' : |V'| = alpha*n, G[V'] 伪森林}  (CM(d), k = alpha*n):
  E[X] = C(n,k) * sum_e N^PF_{k,e}(d) * (d(n-k))_{dk-2e} * (d(n-k)-dk+2e-1)!! / (dn-1)!!
  N^PF_{k,e} = sum_{H 伪森林 simple, |E|=e} prod_v (d)_{g_v(H)}  (诱导计数).

EGF 塌缩 (R346): 树分量 e=v-1、单环分量 e=v 斜率对角 =>
  N^PF_{k,e} = k! * [w^k] ( Tw(w)^{k-e}/(k-e)! ) * exp(Uw(w)),  w = z*y;
  Tw_m = N_tree(m)/m!,  Uw_m = N_uni(m)/m!  (单环取 l>=3, 即简单图口径);
  植树 EGF P = z*y*d*(1+P)^{d-1}, Lagrange 闭式 [z^s]P = d^s C(s(d-1), s-1)/s;
  t_m = D_d(m-1) - (d^2/2) D_{2d-2}(m-2)   [log 域减法],
  u_m = sum_{l=3..m} ((d)_2)^l/(2l) * D_{l(d-2)}(m-l),
  D_c(s) = [w^s](1+P)^c = lse_j [C(c,j) (P^j)_s].

验证层: L1 暴力枚举 k<=6; L2 森林还原 (u=0) 阈值对照 Feng-Zhou b(d) (R52);
L3 有限 k 收敛外推. 输出: decycling_results/firstmoment/pseudoforest_alpha1_table.json
"""
from __future__ import annotations

import argparse
import json
from math import lgamma, log, comb
from scipy.special import gammaln

import numpy as np

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from decycling.paths import out as result_path

NEG = -np.inf
LOG2 = log(2.0)


def lse(a):
    """log-sum-exp over an array (handles -inf)."""
    a = np.asarray(a, dtype=float)
    m = np.max(a)
    if not np.isfinite(m):
        return NEG
    return m + log(np.sum(np.exp(a - m)))


def conv_log(a, b):
    """1-D log-domain convolution (Toeplitz 列向 logaddexp, 无全局平移下溢)."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    K, E = len(a), len(b)
    Bmat = np.full((K, K + E - 1), NEG)
    for i in range(K):
        if np.isfinite(a[i]):
            Bmat[i, i:i + E] = b
    M = a[:, None] + Bmat
    with np.errstate(invalid="ignore"):
        out = np.logaddexp.reduce(M, axis=0)
    return out


def lfact(M):
    """ln((2M-1)!!); M=0 -> 0."""
    return lgamma(2 * M + 1) - M * LOG2 - lgamma(M + 1)


def lfalling(N, j):
    """ln (N)_j; j > N -> -inf."""
    if j > N:
        return NEG
    return lgamma(N + 1) - lgamma(N - j + 1)


def log_diff(a, b):
    """ln(exp(a) - exp(b)), requires a > b (返回 None 若数值失败)."""
    if not np.isfinite(a):
        return NEG
    if not np.isfinite(b):
        return a
    if a <= b:
        return None
    return a + log(-np.expm1(b - a))


# ---------------------------------------------------------------- 核心机器
def plant_coeffs(d, K):
    """p[s] = ln [w^s] P = ln( d^s C(s(d-1), s-1) / s ), s>=1."""
    p = np.full(K + 1, NEG)
    for s in range(1, K + 1):
        big = s * (d - 1)
        if big < 20:
            lc = log(comb(big, s - 1))
        else:
            lc = lgamma(big + 1) - lgamma(s) - lgamma(big - s + 2)
        p[s] = s * log(d) + lc - log(s)
    return p


def build_tables(d, K, forest_only=False):
    """返回 (t, u) 分量 EGF 对数系数列 (长度 K+1)."""
    p = plant_coeffs(d, K)
    # powP[j][s] = ln [w^s] P^j
    powP = np.full((K + 1, K + 1), NEG)
    powP[0, 0] = 0.0
    for j in range(1, K + 1):
        powP[j] = conv_log(powP[j - 1], p)[: K + 1]

    def D_row(c):
        """D_c(s) for s=0..K, 向量化: lse_j [lbin_j + powP[j, s]]."""
        js = np.arange(0, min(c, K) + 1)
        if len(js) == 0:
            row = np.full(K + 1, NEG); row[0] = 0.0; return row
        lb = gammaln(c + 1) - gammaln(js + 1) - gammaln(c - js + 1)
        mat = lb[:, None] + powP[js, :]
        with np.errstate(invalid="ignore"):
            return np.logaddexp.reduce(mat, axis=0)

    Dd = D_row(d)
    D2 = D_row(2 * d - 2)
    ld2 = 2.0 * log(d)
    t = np.full(K + 1, NEG)
    t[1] = 0.0
    for m in range(2, K + 1):
        a = Dd[m - 1]
        b = D2[m - 2] + ld2 - LOG2
        v = log_diff(a, b)
        if v is None:
            raise ArithmeticError(f"t[{m}] log 减法失败 d={d}: {a} vs {b}")
        t[m] = v
    if forest_only:
        return t, np.full(K + 1, NEG)
    d2 = d * (d - 1)
    # 预计算 D_{l(d-2)} 行 (l=3..K), 向量化
    Drows = {l: D_row(l * (d - 2)) for l in range(3, K + 1)}
    lterm = {l: l * log(d2) - log(2 * l) for l in range(3, K + 1)}
    u = np.full(K + 1, NEG)
    for m in range(3, K + 1):
        terms = [lterm[l] + Drows[l][m - l] for l in range(3, m + 1)
                 if np.isfinite(Drows[l][m - l])]
        if terms:
            u[m] = lse(np.array(terms))
    return t, u


def npf_log_table(d, K, forest_only=False):
    """N[k,e] = ln( k! [w^k] Tw^{k-e}/(k-e)! exp(Uw) ), (K+1)^2 log 矩阵."""
    t, u = build_tables(d, K, forest_only)
    # G = exp(Uw)  (1-D, EGF 递推 s G_s = sum i u_i G_{s-i})
    G = np.full(K + 1, NEG)
    G[0] = 0.0
    for s in range(1, K + 1):
        acc = NEG
        for i in range(1, s + 1):
            if np.isfinite(u[i]) and np.isfinite(G[s - i]):
                acc = np.logaddexp(acc, log(i) + u[i] + G[s - i])
        G[s] = acc - log(s) if np.isfinite(acc) else NEG
    # A[k,t] = ln [w^k] Tw^t / t!
    A = np.full((K + 1, K + 1), NEG)
    A[0, 0] = 0.0
    prev = np.full(K + 1, NEG)
    prev[0] = 0.0
    for tt in range(1, K + 1):
        cur = conv_log(prev, t)[: K + 1] - log(tt)
        A[:, tt] = cur
        prev = cur
    # N[k,e]:  conv_t = conv(A[:,t], G);  N[k, k-t] = ln k! + conv_t[k]
    lfk = np.array([lgamma(k + 1) for k in range(K + 1)])
    N = np.full((K + 1, K + 1), NEG)
    for tt in range(K + 1):
        c = conv_log(A[:, tt], G)[: K + 1]
        for k in range(tt, K + 1):
            if np.isfinite(c[k]):
                N[k, k - tt] = lfk[k] + c[k]
    return N


# ---------------------------------------------------------------- 一阶矩
def fm_rate(alpha, d, Nlog, k):
    """(1/n) ln E[X_alpha] 以 k = alpha*n 固定; Nlog = N 表 (需 k <= len-1)."""
    n = k / alpha
    dn, dk = d * n, d * k
    base = lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)
    lden = lfact(dn / 2.0)
    best = NEG
    for e in range(0, k + 1):
        if not np.isfinite(Nlog[k, e]):
            continue
        cross = dk - 2 * e
        if cross < 0 or cross > d * (n - k):
            continue
        val = Nlog[k, e] + lfalling(d * (n - k), cross) + lfact((d * (n - k) - cross) / 2.0) - lden
        if val > best:
            best = val
    return (base + best) / n if np.isfinite(best) else NEG


def threshold(d, Nlog, k):
    """alpha_1 = sup{alpha: rate >= 0}."""
    grid = np.linspace(0.05, 0.999, 300)
    vals = np.array([fm_rate(a, d, Nlog, k) for a in grid])
    ok = np.where(vals >= 0)[0]
    if len(ok) == 0:
        return 0.0
    a_lo, a_hi = grid[ok[-1]], grid[min(ok[-1] + 1, len(grid) - 1)]
    if a_hi <= a_lo:
        return a_lo
    for _ in range(45):
        mid = 0.5 * (a_lo + a_hi)
        if fm_rate(mid, d, Nlog, k) >= 0:
            a_lo = mid
        else:
            a_hi = mid
    return 0.5 * (a_lo + a_hi)


# ---------------------------------------------------------------- L1 暴力
def brute_npf(k, e, d):
    """全枚举 k 顶点 e 边简单图, 累计伪森林权重 prod_v (d)_{g_v} (k<=7 用)."""
    from itertools import combinations
    edges = list(combinations(range(k), 2))
    total = 0.0
    for subset in combinations(range(len(edges)), e):
        deg = [0] * k
        ok = True
        for idx in subset:
            u, v = edges[idx]
            deg[u] += 1
            deg[v] += 1
            if deg[u] > d or deg[v] > d:
                ok = False
                break
        if not ok:
            continue
        parent = list(range(k))

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        cyc = 0
        ncomp = k
        for idx in subset:
            u, v = edges[idx]
            ru, rv = find(u), find(v)
            if ru == rv:
                cyc += 1
            else:
                parent[ru] = rv
                ncomp -= 1
        # 伪森林 <=> 每分量 e_i <= v_i (逐分量判, cyc<=ncomp 是必要非充分)
        vcount, ecount = {}, {}
        for v in range(k):
            r = find(v)
            vcount[r] = vcount.get(r, 0) + 1
        for idx in subset:
            r = find(edges[idx][0])
            ecount[r] = ecount.get(r, 0) + 1
        if any(ecount.get(r, 0) > vcount[r] for r in vcount):
            continue
        w = 1.0
        for v in range(k):
            for j in range(deg[v]):
                w *= d - j
        total += w
    return total


# ---------------------------------------------------------------- 主流程
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--K", type=int, default=120)
    ap.add_argument("--dmax", type=int, default=8)
    ap.add_argument("--skip-brute", action="store_true")
    args = ap.parse_args()
    K = args.K
    res = {"meta": {"K": K, "dmax": args.dmax}, "validation": {}, "alpha1": {}}

    if not args.skip_brute:
        l1 = []
        for d in (3, 4, 5):
            N = npf_log_table(d, 8)
            bad = []
            for k in range(1, 7):
                for e in range(0, k + 1):
                    a = float(N[k, e])
                    bb = brute_npf(k, e, d)
                    b = log(bb) if bb > 0 else NEG
                    if abs(a - b) > 1e-9:
                        bad.append({"k": k, "e": e, "dp": a, "brute": float(b)})
            l1.append({"d": d, "pass": len(bad) == 0, "bad": bad[:5]})
        res["validation"]["L1_brute_k6"] = l1

    l2 = []
    anchors = {3: 0.25, 4: 0.33389, 6: 0.42389, 8: 0.49389}
    for d, bref in anchors.items():
        Nf = npf_log_table(d, min(K, 90), forest_only=True)
        a1 = threshold(d, Nf, min(80, K - 10))
        l2.append({"d": d, "b_ref": bref, "b_comp": 1.0 - a1, "diff": abs(1.0 - a1 - bref)})
    res["validation"]["L2_forest_b(d)"] = l2

    for d in range(3, args.dmax + 1):
        N = npf_log_table(d, K)
        rows = []
        for kk in (K // 3, K // 2, K):
            a1 = threshold(d, N, kk)
            rows.append({"k": kk, "alpha1": round(a1, 6),
                         "edge_bound": round(d / (2.0 * (d - 1.0)), 6),
                         "gap_to_bound": round(d / (2.0 * (d - 1.0)) - a1, 6)})
        res["alpha1"][str(d)] = rows

    path = result_path("firstmoment", "pseudoforest_alpha1_table.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print("saved:", path)
    print(json.dumps(res["validation"], ensure_ascii=False, indent=1))
    for d, rows in res["alpha1"].items():
        print("d=" + d, rows)


if __name__ == "__main__":
    main()
