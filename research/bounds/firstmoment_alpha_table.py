# -*- coding: utf-8 -*-
"""第十四轮 · 定理 G 常数表: alpha_d(c) 与新下界 l_new = max{Psi, 1-α_m, 1-α_d}.

重型计算 (每个 c 约 5-15 分钟): 求根 + 解结构留档.
用法: python research/bounds/firstmoment_alpha_table.py [c1 c2 ...]
输出: decycling_results/firstmoment/alpha_d_v1.json + logs/round14_alpha_table.txt
"""
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out as _out  # noqa: E402

from decycling import degcond as DG       # noqa: E402
from decycling import condmoment as CM    # noqa: E402
from decycling import mathcore as mc      # noqa: E402

SA_CERTS = {1.5: 0.0139, 2.0: 0.0520, 3.0: 0.1408, 4.0: 0.2210,
            6.0: 0.3429, 8.0: 0.4286, 10.0: 0.5000}
THETA_RS = {2.0: 0.0290, 3.0: 0.1150, 4.0: 0.1916, 5.0: 0.2552,
            6.0: 0.3100, 8.0: 0.3949, 10.0: 0.4594}   # 第九轮 RS 支


def main():
    cs = [float(x) for x in sys.argv[1:]] or [1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0]
    out_path = _out("firstmoment", "alpha_d_v1.json")
    rows = []
    print(f"{'c':>5} {'α_m':>8} {'α_d':>8} {'1-α_m':>8} {'1-α_d':>8} {'Ψ':>8} "
          f"{'ℓ_old':>8} {'ℓ_new':>8} {'u_∞':>8} {'SA':>7} {'θ_RS':>7} "
          f"{'u/ℓ_old':>7} {'u/ℓ_new':>7} {'γ':>3}")
    for c in cs:
        t0 = time.time()
        am = CM.alpha_m(c)
        ad = DG.alpha_d(c)
        psi = mc.psi_const(c)
        u_inf = mc.u_fluid_extrap(c)
        sa = SA_CERTS.get(c)
        theta = THETA_RS.get(c)
        l_old = max(psi, 1 - am)
        l_new = max(psi, 1 - am, 1 - ad) if ad is not None else l_old
        # 解结构
        gamma_frac = None
        if ad is not None:
            v, gam, d, bp = DG.g_d(ad, c, return_details=True)
            gamma_frac = None if gam is None else float(gam.sum())
        row = dict(c=c, alpha_m=am, alpha_d=ad, one_minus_am=1 - am,
                   one_minus_ad=None if ad is None else 1 - ad,
                   psi=psi, l_old=l_old, l_new=l_new, u_inf=u_inf,
                   sa=sa, theta_rs=theta,
                   u_over_l_old=u_inf / l_old if l_old > 0 else None,
                   u_over_l_new=u_inf / l_new if l_new > 0 else None,
                   gamma_frac=gamma_frac, secs=round(time.time() - t0, 1))
        rows.append(row)
        ad_s = f"{ad:.5f}" if ad is not None else "—"
        print(f"{c:>5} {am:>8.5f} {ad_s:>8} {1-am:>8.5f} "
              f"{'' if ad is None else format(1-ad, '>8.5f'):>8} {psi:>8.5f} "
              f"{l_old:>8.5f} {l_new:>8.5f} {u_inf:>8.5f} "
              f"{sa if sa else 0:>7.4f} {theta if theta else 0:>7.4f} "
              f"{u_inf/l_old:>7.3f} {u_inf/l_new:>7.3f} "
              f"{gamma_frac if gamma_frac else 0:>5.2f}  "
              f"[{row['secs']}s]")
        # 增量落盘 (防中断)
        json.dump(rows, open(out_path, "w", encoding="utf-8"), indent=1,
                  ensure_ascii=False, default=float)
    print(f"\n-> {out_path}")


if __name__ == "__main__":
    main()
