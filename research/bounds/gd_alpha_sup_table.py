# -*- coding: utf-8 -*-
"""第 21 轮 · R21-C: alpha_d 权威常数表 (FOC 一致族 sup 口径).

第 21 轮发现: 第 14-15 轮的 grid/族S 求解器在 c=3/4/6 卡熵墙 (SLSQP 前向
差分在 r_q=0 处失明), g_d 被系统性低估 => alpha_d 被高估 => 下界 1-alpha_d
落在不安全侧. FOC 一致族 (degcond.g_d_foc) 给出严格更高的 sup
(c=3 α=0.87: 0.000290 -> 0.039061, x135; c=4 α=0.79: 0.0418 -> 0.0653;
c=10 α=0.53: 0.0395 -> 0.0439), 全部经 boundary_kkt_certify 一阶认证 PASS.
本表用 degcond.alpha_d_sup (FOC 二分 + 全族 max 复核) 重算常数表,
替代第 15 轮的 alpha_d_table.json (保留为历史对照).

用法: python research/bounds/gd_alpha_sup_table.py            全表
      python research/bounds/gd_alpha_sup_table.py --c 3,4    逐 c 碎片
      python research/bounds/gd_alpha_sup_table.py --merge    合并碎片落盘
碎片: decycling_results/firstmoment/alpha_d_sup_frag_c*.json
整表: decycling_results/firstmoment/alpha_d_sup_table.json
"""
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out as _out  # noqa: E402

CS_ALL = [1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0]


def _frag(c):
    return _out("firstmoment", f"alpha_d_sup_frag_c{c}.json")


def compute(c, use_best=False):
    from decycling.combinatorics import degcond as DG
    from decycling.combinatorics import condmoment as CM
    from decycling.graphthy import mathcore as mc
    t0 = time.time()
    if use_best:
        # 小 c 口径: grid/族S 最优为内点 (无熵墙), alpha_d_best 已准确;
        # FOC 多起点在小 c 高 α 区延拓链耗时失控, 以此兜底 (第 21 轮注记)
        ad_sup = DG.alpha_d_best(c)
        src = "best(R15)"
    else:
        ad_sup = DG.alpha_d_sup(c)
        src = "sup(R21)"
    row = dict(c=c, alpha_d_sup=ad_sup, alpha_d_src=src,
               secs=round(time.time() - t0, 1))
    if ad_sup is not None:
        psi = mc.bounds(c).get("Psi")
        am = CM.alpha_m(c)
        parts = {"psi": psi}
        if am:
            parts["1-am"] = 1 - am
        parts["1-ad"] = 1 - ad_sup
        l_new = max(parts.values())
        u_inf = mc.u_fluid_extrap(c)
        if l_new > u_inf:
            raise RuntimeError(
                f"c={c}: 硬一致性违反 l_new={l_new:.6f} > u_inf={u_inf:.6f} "
                f"(alpha_d={ad_sup} 低估, 求值失败污染二分; 不落盘)")
        row.update(alpha_m=am, psi=psi,
                   one_minus_alpha_m=(1 - am) if am else None,
                   one_minus_alpha_d=1 - ad_sup, l_new=l_new,
                   l_new_src=max(parts, key=parts.get), u_inf=u_inf,
                   window=(u_inf / l_new) if l_new > 0 else None)
    with open(_frag(c), "w", encoding="utf-8") as f:
        json.dump(row, f, indent=1, ensure_ascii=False, default=float)
    return row


def merge(cs):
    rows = []
    for c in cs:
        if os.path.exists(_frag(c)):
            rows.append(json.load(open(_frag(c), encoding="utf-8")))
    rows.sort(key=lambda r: r["c"])
    p = _out("firstmoment", "alpha_d_sup_table.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1, ensure_ascii=False, default=float)
    print(f"{'c':>5} {'a_d(sup)':>10} {'1-a_d':>9} {'l_new':>9} {'来源':>6} "
          f"{'u_inf':>9} {'u/l':>7} {'s':>6}")
    for r in rows:
        if r.get("l_new") is None:
            print(f"{r['c']:>5}  (alpha_d_sup 求解失败)")
            continue
        print(f"{r['c']:>5} {r['alpha_d_sup']:>10.5f} "
              f"{r['one_minus_alpha_d']:>9.5f} {r['l_new']:>9.5f} "
              f"{r['l_new_src']:>6} {r['u_inf']:>9.5f} {r['window']:>7.3f} "
              f"{r['secs']:>6.0f}")
    print(f"-> {p}")


def main():
    if "--merge" in sys.argv:
        merge(CS_ALL)
        return
    cs = CS_ALL
    use_best = "--best" in sys.argv
    if "--c" in sys.argv:
        i = sys.argv.index("--c")
        cs = [float(x) for x in sys.argv[i + 1].split(",")]
    for c in cs:
        r = compute(c, use_best=use_best or c <= 2.0)
        print(json.dumps(r, ensure_ascii=False, default=float), flush=True)


if __name__ == "__main__":
    main()
