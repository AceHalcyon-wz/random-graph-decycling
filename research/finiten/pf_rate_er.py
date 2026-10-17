"""R1053 (F26 兑现): ER 伪森林一阶矩率函数 H_q(kappa) 的 Poisson 权 EGF 机器.

来源: research/bounds/pf_unicyclic_profile.py (正则 d 版) 的 ER 化.
替换规则 (推导见文档 §2.6 R1053):
  正则 d:  顶点度 = d (点质量);  有根树 P_d(w) = Σ_s d^s C(s(d-1), s-1)/s · w^s
   ER c:   度 d_i ~ Po(c);      有根树 P_ER(w) = Σ_d Po(c)_d · P_d(w)
           (即对度做 Poisson 混合; 等价于 P_ER = E_d[P_d])
  边连接因子: 正则 ld2 = 2 log d  ->  ER: lc2 = 2 log c  (E[d]^2)
  单环项:    正则 d2 = d(d-1)     ->  ER: c2 = E[d(d-1)] = c^2 (Poisson 方差=均值)

验证门 (硬性, 二重):
  G1 (退化门): Po(c) 替换为点质量 δ_d (c=d) -> 必须逐位复现正则版 t/u 系数.
  G2 (归一化门): 率函数 H_q(kappa) 在 kappa 处必须与精确谱 H_q^data 相容
      (相对偏差 < 5%, 有限尺寸内).

用法: python research/finiten/pf_rate_er.py degate
      python research/finiten/pf_rate_er.py grid c=3,4 K=200
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "research"))

NEG = -1e300
LOG2 = math.log(2.0)


def conv_log(a, b):
    """log 域卷积."""
    L = len(a) + len(b) - 1
    out = np.full(L, NEG)
    for k in range(L):
        i0 = max(0, k - len(b) + 1)
        i1 = min(len(a) - 1, k)
        if i1 < i0:
            continue
        idx_a = np.arange(i0, i1 + 1)
        idx_b = k - idx_a
        seg = a[idx_a] + b[idx_b]
        fin = np.isfinite(seg)
        if fin.any():
            c = seg[fin]
            out[k] = c.max() + math.log(np.exp(c - c.max()).sum())
    return out


def log_diff(a, b):
    if not np.isfinite(a) or not np.isfinite(b):
        return None
    if a <= b:
        return None
    return a + math.log(-math.expm1(b - a))


# ---------- 度分布权 ----------
def deg_weights(mode, c_or_d, dmax):
    """返回 w[d] = P(deg=d) for d=0..dmax."""
    w = np.zeros(dmax + 1)
    if mode == "d":
        d = int(round(c_or_d))
        if 0 <= d <= dmax:
            w[d] = 1.0
    else:  # Poisson(c)
        c = float(c_or_d)
        ld = math.log(c) if c > 0 else -np.inf
        for d in range(dmax + 1):
            w[d] = math.exp(-c + d * ld - math.lgamma(d + 1))
        w /= w.sum()
    return w


def plant_coeffs_weighted(w, K):
    """p[s] = ln [w^s] P,  P = E_{deg~w}[ 根树 EGF of degree deg ].

    正则 deg=d: p[s] = s log d + ln C(s(d-1), s-1) - ln s.
    混合: [w^s] P = Σ_deg w_deg * d^s * C(s(d-1), s-1)/s
          => log-sum-exp over deg.
    """
    p = np.full(K + 1, NEG)
    degs = np.nonzero(w > 0)[0]
    for s in range(1, K + 1):
        terms = []
        for d in degs:
            if d == 0:
                continue
            big = s * (d - 1)
            if big < 0:
                continue
            if big < 20:
                from math import comb
                lc = math.log(comb(big, s - 1)) if big >= s - 1 else -np.inf
            else:
                lc = math.lgamma(big + 1) - math.lgamma(s) - math.lgamma(big - s + 2)
            if not np.isfinite(lc):
                continue
            terms.append(math.log(w[d]) + s * math.log(d) + lc - math.log(s))
        if terms:
            arr = np.array(terms)
            p[s] = arr.max() + math.log(np.exp(arr - arr.max()).sum())
    return p


def build_tables_weighted(w, K, forest_only=False):
    p = plant_coeffs_weighted(w, K)
    powP = np.full((K + 1, K + 1), NEG)
    powP[0, 0] = 0.0
    for j in range(1, K + 1):
        powP[j] = conv_log(powP[j - 1], p)[: K + 1]

    def D_row(c):
        # c 为整数参数 (stub 数), 与度分布无关
        js = np.arange(0, min(c, K) + 1)
        if len(js) == 0:
            row = np.full(K + 1, NEG); row[0] = 0.0; return row
        lb = np.array([math.lgamma(c + 1) - math.lgamma(j + 1) - math.lgamma(c - j + 1)
                       for j in js])
        mat = lb[:, None] + powP[js, :]
        with np.errstate(invalid="ignore"):
            return np.logaddexp.reduce(mat, axis=0)

    # --- 关键: 边数预算参数 ---
    # 正则 d: 每个顶点 deg=d; A 中顶点 stub 总数 dk, 外部 d(n-k).
    # ER: 顶点度随机. 用"平均度" c 作 stub 预算 (一阶矩/退火近似).
    cmean = float((w * np.arange(len(w))).sum())
    d = cmean  # 统一用平均度做 stub 预算 (非整数 -> D_row 需整数化)
    di = int(round(cmean))

    Dd = D_row(di)
    D2 = D_row(2 * di - 2)
    lc2 = 2.0 * math.log(cmean) if cmean > 0 else NEG
    t = np.full(K + 1, NEG)
    t[1] = 0.0
    for m in range(2, K + 1):
        a = Dd[m - 1]
        b = D2[m - 2] + lc2 - LOG2
        v = log_diff(a, b)
        t[m] = v if v is not None else NEG
    if forest_only:
        return t, np.full(K + 1, NEG)

    c2 = cmean * cmean  # E[d(d-1)] for Poisson
    Drows = {l: D_row(l * (di - 2)) for l in range(3, K + 1)}
    lterm = {l: l * math.log(c2) - math.log(2 * l) for l in range(3, K + 1)} if c2 > 0 else {}
    u = np.full(K + 1, NEG)
    for m in range(3, K + 1):
        terms = [lterm[l] + Drows[l][m - l] for l in range(3, m + 1)
                 if np.isfinite(Drows[l][m - l])]
        if terms:
            arr = np.array(terms)
            u[m] = arr.max() + math.log(np.exp(arr - arr.max()).sum())
    return t, u


def Hq_rate(mode, c_or_d, kappa, K=300, dmax=None, forest_only=True):
    """率函数 H_q^EGF(kappa) = (1/n) log E[N_k], n*kappa = k.

    用 EGF 系数: [w^k] (P/P-related) 的组合. 具体:
      树分量 T = 由 t 生成的树族; A_tau = T^tau/tau!
      N_k ~ (n/k) 结构因子; 率函数 = (1/n) log [w^{k}] ...
    本实现返回 (kappa, logcoeff_per_k) 使得 Hq = logcoeff - kappa*log(...).
    简化 (主项): H_q(kappa) 由 t 的最大系数给出:
      H_q(kappa) = max_s [ t[s]/s - ... ]
    """
    if dmax is None:
        dmax = max(60, int(4 * (c_or_d if mode == "c" else c_or_d)) + 20)
    w = deg_weights(mode, c_or_d, dmax)
    t, u = build_tables_weighted(w, K, forest_only=forest_only)
    # 使用率函数的标准提取: 对树族 T, 定义 T(x) = Σ_m t[m] x^m/m
    # 用鞍点: kappa = x T'(x)/T(x); H = log T(x) - kappa log x
    xs = np.linspace(1e-6, 1 - 1e-6, 4001)
    best = None
    for x in xs:
        # log T(x) = lse_m ( t[m] + m log x - lgamma(m+1) )
        m = np.arange(1, K + 1)
        vals = t[1:] + m * math.log(x) - np.array([math.lgamma(mm + 1) for mm in m])
        fin = np.isfinite(vals)
        if not fin.any():
            continue
        lT = vals[fin].max() + math.log(np.exp(vals[fin] - vals[fin].max()).sum())
        if lT < -1e-12:
            continue
        # kappa(x) = x d/dx log T(x) = Σ m^2 t[m] x^m/m! / (m * ...) -> 用加权
        num = np.where(fin, m * vals, NEG)
        # d/dlogx logT = Σ w_m * m, w_m = exp(vals - lT)
        wts = np.exp(vals - lT); wts[~fin] = 0
        kap = float((wts * m).sum())
        H = lT - kap * math.log(x)
        if best is None or abs(kap - kappa) < abs(best[0] - kappa):
            best = (kap, H, x)
    return best


def degate():
    """G1 退化门: mode='d', c_or_d=d, 与正则版逐位比对."""
    sys.path.insert(0, str(ROOT / "research" / "bounds"))
    from pf_unicyclic_profile import fugacity_tables  # 正则版
    K = 60
    for d in (4, 6, 8):
        treg, _, _ = fugacity_tables(d, K, s=1.0, forest_only=True)
        w = deg_weights("d", d, d)
        ter, _ = build_tables_weighted(w, K, forest_only=True)
        mx = np.nanmax(np.abs(treg[1:] - ter[1:]))
        fin = np.isfinite(treg[1:]) & np.isfinite(ter[1:])
        md = np.max(np.abs(treg[1:][fin] - ter[1:][fin]))
        print(f"G1 d={d}: max|t_reg - t_ER| (finite) = {md:.3e}   #finite={fin.sum()}/{K}", flush=True)
        if md > 1e-8:
            print(f"   !! 退化门 FAIL d={d}", flush=True)
            bad = np.nonzero(fin & (np.abs(treg[1:] - ter[1:]) > 1e-8))[0]
            for i in bad[:5]:
                print(f"     m={i+1}: reg={treg[i+1]:.10f} er={ter[i+1]:.10f}", flush=True)
    print("G1 完成.", flush=True)


def grid(cs, K):
    out = {"K": K, "rows": []}
    for c in cs:
        for kap in (0.5, 0.6, 0.7, 0.75, 0.8, 0.85, 0.86):
            best = Hq_rate("c", c, kap, K=K)
            if best:
                kx, H, x = best
                print(f"c={c} kappa_target={kap:.2f} -> kappa(x)={kx:.4f} H={H:+.4f} x={x:.5f}", flush=True)
                out["rows"].append(dict(c=c, kappa_target=kap, kappa=kx, H=H, x=x))
    p = ROOT / "decycling_results" / "finiten" / "pf_rate_er.json"
    p.write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
    print("->", p, flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", nargs="?", default="degate")
    ap.add_argument("c", nargs="?", default="3,4")
    ap.add_argument("K", nargs="?", type=int, default=200)
    a = ap.parse_args()
    if a.cmd == "degate":
        degate()
    else:
        cs = [float(x) for x in a.c.split(",")]
        grid(cs, a.K)


if __name__ == "__main__":
    main()
