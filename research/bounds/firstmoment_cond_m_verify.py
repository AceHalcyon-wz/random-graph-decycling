# -*- coding: utf-8 -*-
"""第十二轮 · 独立验证: 条件化一阶矩指数率 g_m(alpha) 的精确有限 n 检验.

【第 13 轮起为薄封装】精确对数域 DP 的实现唯一来源为 `decycling.forestcount`.
本文件曾与核心库整段重复（log_tau / log_A_coeffs / forest_totals /
exponent_gp / exponent_gm 五个函数逐行相同），第 13 轮按"单一实现源"约定
改为别名转发，保留 CLI 以便复跑历史留档。

验证对象 (decycling.condmoment 的闭式):
  g_p(a)   G(n,c/n) 退火一阶矩指数率 (已知 = 定理 B 的 g, 交叉验证)
  g_m(a)   G(n,m=cn/2) 条件化一阶矩指数率 (定理 F, 第十二轮新结果)

独立路径 (不复用闭式, 完全从组合定义出发, 对数域精确 DP):
  f_{k,j} = k! * [u^k] T(u)^t / t!,   t = k - j = 分量数,  T(u)=sum s^{s-2}u^s/s!
    G(n,m):  E = C(n,k) sum_j f_{k,j} C(N-K2, m-j)/C(N,m)
    G(n,p):  E = C(n,k) sum_j f_{k,j} lam^j (1-p)^{K2-j}

有限 n 指数应自下方单调收敛到闭式值 (与定理 B 的 V3 外推同一协议).

用法:
    python research/bounds/firstmoment_cond_m_verify.py [c] [alpha,alpha,...] [n,n,...]
例:
    python research/bounds/firstmoment_cond_m_verify.py 8 0.60 200,400,800,1600
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling import forestcount as FC                    # noqa: E402
from decycling.condmoment import g_p, g_m                  # noqa: E402

# 别名转发 (历史符号名 -> 核心库)
log_tau = FC.log_tau
log_A_coeffs = FC.log_A_coeffs
forest_totals = FC.forest_totals
exponent_gp = FC.exponent_gp
exponent_gm = FC.exponent_gm

_GAUGE_NOTE = (
    "对数域逐行 log-sum-exp (max-plus 卷积); "
    "刻意不用 FFT —— 非负向量直接卷积的动态范围不足 (见 forestcount docstring)"
)


def log_binom(nn, kk):
    """自然对数二项式系数 (历史辅助函数, 保留兼容)。"""
    return FC._log_binom(nn, kk)


if __name__ == "__main__":
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    alphas = [float(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [0.85]
    ns = [int(x) for x in sys.argv[3].split(",")] if len(sys.argv) > 3 else [200, 400, 800, 1600]
    print(f"c = {c}")
    for al in alphas:
        print(f"\n--- alpha = {al}   闭式: g_p = {g_p(al,c):.6f}   g_m = {g_m(al,c):.6f}")
        prev_p = prev_m = None
        for n in ns:
            ep = exponent_gp(n, c, al)
            em = exponent_gm(n, c, al)
            dp = "" if prev_p is None else f"  Δ={ep-prev_p:+.5f}"
            dm = "" if prev_m is None else f"  Δ={em-prev_m:+.5f}"
            print(f"  n={n:<6} G(n,p): {ep:.6f} (残差 {g_p(al,c)-ep:+.5f}){dp}"
                  f"   G(n,m): {em:.6f} (残差 {g_m(al,c)-em:+.5f}){dm}")
            prev_p, prev_m = ep, em
