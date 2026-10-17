# -*- coding: utf-8 -*-
"""第十五轮 · R15-A3: g_d 的稳健上确界求解器 (修正第 14 轮表的偏强问题).

**薄封装 (第 21 轮起)**: 族 S (KKT 参数族) 与两族取 max 的全部实现已下沉
核心库 `decycling.combinatorics.degcond` (单一实现源约定):
  build_profile   -> degcond.build_profile_S
  g_d_sub         -> degcond.g_d_sub          (族 S 最大值)
  polish_full     -> degcond.polish_full      (全空间 SLSQP 精修)
  g_d_best        -> degcond.g_d_best         (max(族G, 族S, 精修))
  alpha_d_best    -> degcond.alpha_d_best
第 21 轮新增 FOC 一致族 (degcond.g_d_foc / g_d_sup / alpha_d_sup):
c=3/4/6 的决定性来源 (grid/族S 在该区卡熵墙低估, 见 gd_foc_sup.py 留档).

## 历史问题 (第 15 轮原文)
gd_kkt_verify.py 证实: 第 14 轮的结构化网格优化器 (degcond.g_d) 在
c=8 处**漏解** —— 独立复核可行的 KKT 解把 g_d 从 0.001316 抬到 0.006424,
再经联合 SLSQP 精修到 0.007718 (alpha=0.60; alpha=0.50 处 0.3559->0.3841).
g_d 是上确界 sup: 网格低估 g_d => 零点 alpha_d 被**高估** => 下界 1-alpha_d
被高估 = 不安全侧. 第 14 轮常数表必须重算.

用法: python research/bounds/gd_sup_robust.py [--table] [--c 3 4 6 8 10]
"""
import json
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out as _out  # noqa: E402

from decycling.combinatorics import degcond as DG  # noqa: E402

# ---- 薄封装转发 (兼容旧调用签名) ----
build_profile = DG.build_profile_S
g_d_sub = DG.g_d_sub
polish_full = DG.polish_full
g_d_best = DG.g_d_best
alpha_d_best = DG.alpha_d_best
_clamp_bp = DG._clamp_bp_S
_score = DG._score_fs


def main():
    table = "--table" in sys.argv
    print(f"{'c':>5} {'alpha':>7} {'grid g_d':>11} {'族S g_d':>11} "
          f"{'FOC g_d':>11} {'best':>11} {'src':>6} {'s':>6}")
    cases = []
    if table:
        cs = [3.0, 4.0, 6.0, 8.0, 10.0]
        argv = sys.argv
        if "--c" in argv:
            i = argv.index("--c")
            cs = [float(x) for x in argv[i + 1:] if x.replace(".", ""
                                                              ).isdigit()]
        for c in cs:
            for a in (0.5, 0.7, 0.9):
                if a > 1.0 / c:
                    cases.append((c, a))
    else:
        cases = [(3.0, 0.87), (3.0, 0.80), (8.0, 0.60), (8.0, 0.50),
                 (6.0, 0.68), (4.0, 0.79)]
    rows = []
    for c, a in cases:
        t0 = time.time()
        pi = DG.pois_profile(c, 40)
        vg, gam, d, bp = DG.g_d(a, c, Q=40, pi=pi, return_details=True)
        vs = g_d_sub(a, c, Q=40, pi=pi, grid_seed=(gam, d, bp))
        vf = DG.g_d_foc(a, c, Q=40, pi=pi)
        best = max(vg, vs, vf)
        src = ("grid" if best == vg else "sub" if best == vs else "foc")
        print(f"{c:>5} {a:>7.3f} {vg:>11.6f} {vs:>11.6f} {vf:>11.6f} "
              f"{best:>11.6f} {src:>6} {time.time()-t0:>6.1f}")
        rows.append(dict(c=c, alpha=a, grid=float(vg), sub=float(vs),
                         foc=float(vf), best=float(best), src=src,
                         secs=round(time.time() - t0, 1)))
    out = _out("firstmoment", "gd_sup.json")
    json.dump(rows, open(out, "w", encoding="utf-8"), indent=1,
              ensure_ascii=False, default=float)
    print(f"\n-> {out}")


if __name__ == "__main__":
    main()
