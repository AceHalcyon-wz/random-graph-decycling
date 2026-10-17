# -*- coding: utf-8 -*-
"""定理 F（m 条件化）并入常数表 —— 下界 l(c) = max{Psi(c), 1-alpha_m(c)}.

l 与既有上界 u_inf(c) 及空腔预测 theta_RS(c) 三方对照.
判据: 若 l(c) > theta_RS(c), 则 RS 预测在该 c 处被严格证伪 (φ/n >= l).

**theta_RS 一律取权威口径**: decycling_results/cavity/theta_rs_c{c}.json
（分布级阻尼 + 环验证 + 二分熵危机的定表碎片）. 早期逐指标混合阻尼口径的
theta_RS 已于第 16 轮裁决作废并删除, 切勿再引用.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from decycling.paths import out as _out  # noqa: E402

from decycling import mathcore as mc  # noqa: E402
from decycling.combinatorics.condmoment import g_p, g_m, threshold  # noqa: E402
from decycling.paths import out  # noqa: E402


def alpha_star_p(c):
    """旧阈值: 退火 (G(n,p)) 一阶矩零点."""
    return threshold(lambda a: g_p(a, c), c)


def alpha_m(c):
    """新阈值: 条件化 (G(n,m)) 一阶矩零点."""
    return threshold(lambda a: g_m(a, c), c)


def main():
    cs = (1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0)
    thr_rs = {}
    for c in cs:
        p = out("cavity", f"theta_rs_c{c}.json")
        if os.path.exists(p):
            d = json.load(open(p, encoding="utf-8"))
            thr_rs[c] = d.get("theta_rs")

    rows = []
    print(f"{'c':>5} {'Psi':>9} {'1-a*':>9} {'1-a_m':>9} {'l_old':>9} {'l_new':>9} "
          f"{'u_inf':>9} {'u/l_new':>8} {'u/l_old':>8} {'th_RS':>9} {'th/l_new':>9}")
    for c in cs:
        b = mc.bounds(c, include_fluid=True)
        psi = b.get("psi")
        if psi is None:
            psi = mc.psi_const(c)
        ap = alpha_star_p(c)
        am = alpha_m(c)
        lo_old = max(psi, 1 - ap)
        lo_new = max(psi, 1 - am)
        u = b.get("u_fluid")
        thr = thr_rs.get(c)
        fr = (thr / lo_new) if thr else None
        print(f"{c:>5} {psi:>9.5f} {1-ap:>9.5f} {1-am:>9.5f} {lo_old:>9.5f} {lo_new:>9.5f} "
              f"{u:>9.5f} {u/lo_new:>8.3f} {u/lo_old:>8.3f} "
              f"{(f'{thr:.5f}' if thr else '   -   '):>9} {(f'{fr:.4f}' if fr else '   -   '):>9}")
        rows.append(dict(c=c, psi=psi, one_minus_alpha_star=1 - ap,
                         one_minus_alpha_m=1 - am, l_old=lo_old, l_new=lo_new,
                         u_inf=u, theta_rs=thr, u_over_l_new=u / lo_new,
                         theta_over_l_new=fr))

    outp = _out("firstmoment", "cond_m_table.json")
    json.dump(rows, open(outp, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(f"\n-> {outp}")
    bad = [r for r in rows if r["theta_over_l_new"] and r["theta_over_l_new"] < 1.0]
    if bad:
        print("!! RS 预测被严格证伪于 c =", [r["c"] for r in bad])
    else:
        print("RS 预测在全部所测 c 处仍与下界相容 (theta_RS > l_new).")


if __name__ == "__main__":
    main()
