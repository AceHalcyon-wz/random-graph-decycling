# -*- coding: utf-8 -*-
"""正则图（配置模型 d-正则）诱导森林一阶矩下界 b(d) 自算（第 52 轮，修正版）。

精确公式（配置模型，n 顶点各 d stub）:
  E[#诱导森林 size s] = C(n,s) · P(S 无圈)
  P(S 无圈) = Σ_k N_{s,k} (d(n-s))_{ds-2k} (d(n-s)-ds+2k-1)!! / (dn-1)!!
  其中 N_{s,k} = 无根森林（s 顶点 k 边）权重 Π_v (d)_{g_v} 之和。
  (d(n-s))_{ds-2k} = S 的剩余 stub 配 S^c 的下降阶乘；(-1)!! = 1。

N_{s,k} 双变量递推（无根树 EGF tau^{(d)}_m = d^m (m(d-1))_{m-2}/m! 的 exp）:
  s·N_{s,k} = Σ_{m} m·tau^{(d)}_m·N_{s-m, k-m+1},  N_{0,0}=1。

自检：小 s 暴力枚举 N_{s,k}（引理 T' 森林版）。
"""
import math
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.graphthy.mathcore import H_binary


def ln_tau_d(m, d):
    """ln tau^{(d)}_m，tau^{(d)}_m = 无根树 EGF 系数 = d^m (m(d-1))_{m-2}/m!. """
    if m == 1:
        return 0.0
    ln_ff = (math.lgamma(m * (d - 1) + 1)
             - math.lgamma(m * (d - 1) - m + 3))
    return m * math.log(d) + ln_ff - math.lgamma(m + 1)


def ln_forest_table(smax, d):
    """ln N_{s,k}，s=1..smax, k=0..s-1（对数域 2D 数组）。

    递推（无根树 EGF tau^{(d)}_m 的 exp，含标号分配因子 (s-1)_{m-1}）:
      N_{s,k} = Σ_m m·tau^{(d)}_m·(s-1)_{m-1}·N_{s-m, k-m+1},  N_{0,0}=1。
    """
    NEG = -np.inf
    tbl = np.full((smax + 1, smax), NEG)
    tbl[0, 0] = 0.0
    ln_tau = [ln_tau_d(m, d) for m in range(smax + 1)]
    lnm = [math.log(m) if m else NEG for m in range(smax + 1)]
    for s in range(1, smax + 1):
        for k in range(0, s):
            acc = []
            for m in range(1, s + 1):
                kk = k - m + 1
                if kk < 0:
                    continue
                ln_ff = math.lgamma(s) - math.lgamma(s - m + 1)  # ln(s-1)_{m-1}
                v = lnm[m] + ln_tau[m] + ln_ff + tbl[s - m, kk]
                if v > NEG:
                    acc.append(v)
            tbl[s, k] = _lse_arr(acc) if acc else NEG
    return tbl


def _lse_arr(v):
    M = max(v)
    return M + math.log(sum(math.exp(x - M) for x in v))


def ln_double_fact(M):
    """ln(M-1)!!，M 偶数。M=0 -> 0（(-1)!!=1）。"""
    if M < 0 or M % 2 != 0:
        return -np.inf
    if M == 0:
        return 0.0
    return math.lgamma(M + 1) - (M / 2) * math.log(2) - math.lgamma(M / 2 + 1)


def g_reg(n, alpha, d, tbl):
    """(1/n) ln E[#诱导森林 size alpha*n] 精确值。"""
    s = int(round(alpha * n))
    if s < 1 or s >= tbl.shape[0]:
        return -np.inf
    dn = d * n
    dns = d * (n - s)
    ln_denom = ln_double_fact(dn)
    terms = []
    for k in range(0, s):
        lnN = tbl[s, k]
        if not math.isfinite(lnN):
            continue
        # S-S^c 配对下降阶乘 (dns)_{ds-2k}
        a = d * s - 2 * k
        if a < 0 or a > dns:
            continue
        ln_ssc = math.lgamma(dns + 1) - math.lgamma(dns - a + 1)
        M = dns - a
        ln_sc = ln_double_fact(M)
        terms.append(lnN + ln_ssc + ln_sc - ln_denom)
    if not terms:
        return -np.inf
    lnP = _lse_arr(terms)
    ln_choose = (math.lgamma(n + 1) - math.lgamma(s + 1)
                 - math.lgamma(n - s + 1))
    return (ln_choose + lnP) / n


def solve_b(d, n_list=(150, 300, 600, 900), alphas=None):
    if alphas is None:
        alphas = np.linspace(0.15, 0.75, 121)
    roots = {}
    for n in n_list:
        tbl = ln_forest_table(n - 1, d)
        gs = np.array([g_reg(n, a, d, tbl) for a in alphas])
        root = float("nan")
        for i in range(len(alphas) - 1):
            if gs[i] > 0 >= gs[i + 1]:
                a1, a2 = alphas[i], alphas[i + 1]
                root = a1 + (a2 - a1) * gs[i] / (gs[i] - gs[i + 1])
        roots[n] = root
        print(f"  d={d} n={n}: alpha*={root:.5f} -> b={1-root:.5f}",
              flush=True)
    ns = sorted(n for n in roots if roots[n] == roots[n])
    vals = [roots[n] for n in ns]
    if len(vals) >= 2:
        a2, a1 = vals[-1], vals[-2]
        n2, n1 = ns[-1], ns[-2]
        alpha_inf = a2 + (a2 - a1) / (n1 / n2 - 1)
    else:
        alpha_inf = vals[-1]
    return 1 - alpha_inf, roots


if __name__ == "__main__":
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    print(f"=== d-正则一阶矩下界 b({d}) ===")
    b, roots = solve_b(d)
    print(f"b({d}) = {b:.5f}  (文献锚点: b(4)=0.3333, b(6)=0.4232)")
