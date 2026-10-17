"""R1112/R1114: 度约束（过量记账恒等式）对最大伪森林候选删除集的定量标定.

机制（新，见 随机图去环数.md 附录 F 的 R1112/R1114）:
  设 H 为图、A ⊆ V(H) 且 H[A] 为伪森林、S = V(H) \\ A，则 **精确恒等式**
      e(S) + e(S,A) = (|E(H)| - |V(H)|) + |S| + tau(A),   tau(A) := H[A] 的树分量数
  （由 e(A) = |A| - tau(A) 与 m = e(A)+e(S)+e(S,A) 即得）。取 H = 2-核 C_2、A = 最大伪森林:
      Sigma(S) := sum_{v in S} d_{C_2}(v) = r_2 + |S| + tau(A) + e(S) >= r_2 + |S|.
  本脚本给出该必要条件的 (a) 常数读数, (b) 由之得到的候选 S 计数上界 (max-entropy/Lagrange).

模式:
  profile  c            2-核剖面常数 + 顶部量词的 Sigma 上界 + slack
  count    c [K]        在 |S|=theta n_2 与 Sigma(S) >= r_2+|S| 两约束下的候选数指数

用法: python research/finiten/degree_constraint_bound.py profile 3
      python research/finiten/degree_constraint_bound.py count 3
"""
import math
import sys

import numpy as np
from scipy.optimize import brentq, fsolve

THETA = {3: 0.13480, 4: 0.21289, 6: 0.33452}   # theta_RS(c)（§0.1 锁定表）


def core_profile(c):
    rho = brentq(lambda r: r - (1 - np.exp(-c * r)), 0.5, 0.999999)
    lam = c * rho
    j = np.arange(2, 200)
    pj = np.exp(-lam + j * math.log(lam) - np.array([math.lgamma(int(x) + 1) for x in j]))
    Z = float(pj.sum())
    return j, pj / Z, Z, lam


def top_sum(j, pi, frac):
    """|S|/n_2 = frac 时 Sigma/n_2 的最大值（取度最高者）。"""
    rem, tot = frac, 0.0
    for deg in range(int(j.max()), 1, -1):
        idx = np.where(j == deg)[0]
        if len(idx) == 0:
            continue
        take = min(rem, float(pi[idx[0]]))
        tot += take * deg
        rem -= take
        if rem <= 1e-15:
            break
    return tot


def H(x):
    x = min(max(x, 1e-300), 1 - 1e-16)
    return -x * math.log(x) - (1 - x) * math.log(1 - x)


def cmd_profile(c):
    j, pi, n2, lam = core_profile(c)
    dbar = float((pi * j).sum())
    r2 = dbar / 2 - 1
    Sf = THETA[c] / n2
    need = r2 + Sf
    top = top_sum(j, pi, Sf)
    print(f"c={c}: lam={lam:.6f} n2/n={n2:.6f} dbar2={dbar:.6f} r2/n2={r2:.6f} |S|/n2={Sf:.6f}")
    print(f"  need Sigma/n2 >= {need:.6f};  top-quantile Sigma/n2 = {top:.6f};  slack = {top-need:.6f}")
    print(f"  ==> e(S)+tau(A) <= {top-need:.6f} n_2 = {(top-need)*n2:.6f} n  (R1112 推论)")


def cmd_count(c):
    j, pi, n2, lam = core_profile(c)
    dbar = float((pi * j).sum())
    r2 = dbar / 2 - 1
    m = THETA[c] / n2
    D = r2 + m

    def cons(u, v):
        s = np.array([1.0 / (1.0 + u * v ** jj) for jj in j])
        return float((pi * s).sum()), float((pi * j * s).sum())

    def eqs(z):
        u, v = np.exp(z)
        a, b = cons(u, v)
        return [a - m, b - D]

    sol = fsolve(eqs, [math.log(0.5), math.log(1.05)], full_output=False)
    u, v = np.exp(sol)
    s = [1.0 / (1.0 + u * v ** jj) for jj in j]
    E = sum(pi[k] * H(s[k]) for k in range(len(j)))
    Eall = H(m)
    print(f"c={c}: |S|/n2={m:.6f}, Sigma/n2={D:.6f}")
    print(f"  候选数上界 (度+过量约束): exp({E:.5f} n_2) = exp({E*n2:.5f} n)")
    print(f"  全集基线 C(n_2,|S|):     exp({Eall:.5f} n_2) = exp({Eall*n2:.5f} n)")
    print(f"  剖面 s_j =", {int(j[k]): round(s[k], 4) for k in range(8)})


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "profile"
    c = float(sys.argv[2]) if len(sys.argv) > 2 else 3.0
    if mode == "profile":
        cmd_profile(c)
    elif mode == "count":
        cmd_count(c)
