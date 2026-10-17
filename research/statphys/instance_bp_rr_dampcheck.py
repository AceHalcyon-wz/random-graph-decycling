# -*- coding: utf-8 -*-
"""RR (K=16) 实例 BP 的阻尼确认（对相干翻转乘数的闭环检验）。

相干乘数 λ_相干(16, β)：β=3.0 处 3.470、β=3.64 处 3.867。
damp=0.5 的阻尼乘数 (1−d)(−λ)+d 分别为 −1.235 / −1.433（|·|>1，故早期
damp0.5 档振荡——当时误以为是"接近 β_d 的玻璃失稳"）。
damp=0.8 的乘数为 −0.694 / −0.673（|·|<1），应收敛。
本脚本只做这一件事：在 K=16, n=20000 实例上跑 damp=0.8/0.9。

用法: python research/statphys/instance_bp_rr_dampcheck.py
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from research.statphys import instance_bp_rr as ribp  # noqa: E402


def main():
    g = ribp.build_rr(20000, 16, seed=0)
    print(f"graph ok: n=20000, K=16, E={len(g['src']) // 2}", flush=True)
    for beta, damp in [(3.0, 0.8), (3.64, 0.8), (3.64, 0.9)]:
        t0 = time.time()
        q0, qR, it, diff, conv = ribp.run_bp(g, beta, iters=1500, damp=damp,
                                             seed=1)
        print(f"K=16 β={beta:5.2f} damp={damp}: "
              f"{'conv' if conv else 'osc '} it={it:5d} res={diff:.2e} "
              f"({time.time() - t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
