# -*- coding: utf-8 -*-
"""第十五轮 · R15-A4: 修正后的 alpha_d / 下界常数表 (并行).

第 15 轮发现第 14 轮的结构化网格优化器在 c>=4 处漏解 (KKT 参数族与全空间
精修给出严格更高的 g_d). g_d 是 sup: 低估 g_d => alpha_d 被高估 => 下界
1-alpha_d 被高估 = 不安全侧. 本表用稳健求解器 g_d_best = max(网格族, KKT
参数族, 各自全空间精修) 重算, 给出**修正后 (偏保守)** 的常数表.

策略: g_d_best >= g_d_grid 且二者对 alpha 单调递减, 故 alpha_d_best >=
alpha_d_grid. 从 alpha_d_grid 出发向上扫描 + 二分, 省去全域粗扫.

用法: python research/bounds/gd_alpha_table.py [--cs 3 4 6 8 10]
"""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "research", "bounds"))
from decycling.paths import out as _out  # noqa: E402


def _worker(args):
    c, ad_grid = args
    from decycling import degcond as DG
    from decycling import mathcore as mc
    from decycling import condmoment as CM
    from gd_sup_robust import g_d_best
    t0 = time.time()
    Q = 40
    pi = DG.pois_profile(c, Q)
    # 向上扫描 (步长 0.002, 最多 +0.05)
    lo = max(1.0 / c, (ad_grid if ad_grid else 1.0 / c) - 0.002)
    hi = min(0.999, (ad_grid if ad_grid else 0.9) + 0.05)
    prev_a, prev_v, bracket = None, None, None
    for a in np.arange(lo, hi + 1e-12, 0.002):
        v = g_d_best(float(a), c, Q=Q, pi=pi)
        if prev_v is not None and prev_v > 0 >= v:
            bracket = (prev_a, float(a))
            break
        prev_a, prev_v = float(a), v
    if bracket is None:
        ad_best = None if prev_v is None or prev_v > 0 else float(hi)
    else:
        a1, a2 = bracket
        for _ in range(26):
            mid = 0.5 * (a1 + a2)
            if g_d_best(mid, c, Q=Q, pi=pi) > 0:
                a1 = mid
            else:
                a2 = mid
            if a2 - a1 < 1e-6:
                break
        ad_best = 0.5 * (a1 + a2)
    ad_grid_v = DG.alpha_d(c, Q=Q)
    out = dict(c=c, alpha_d_grid=ad_grid_v, alpha_d_best=ad_best,
               secs=round(time.time() - t0, 1))
    if ad_best is not None:
        psi = mc.bounds(c).get("Psi")
        am = CM.alpha_m(c)
        parts = {"psi": psi}
        if am:
            parts["1-am"] = 1 - am
        parts["1-ad"] = 1 - ad_best
        l_new = max(parts.values())
        which = max(parts, key=parts.get)
        u_inf = mc.u_fluid_extrap(c)
        out.update(alpha_m=am, psi=psi, one_minus_alpha_m=(1 - am) if am else
                   None, one_minus_alpha_d=1 - ad_best, l_new=l_new,
                   l_new_src=which, u_inf=u_inf,
                   window=(u_inf / l_new) if l_new > 0 else None)
    return out


def main():
    cs = [1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0]
    if "--cs" in sys.argv:
        i = sys.argv.index("--cs")
        cs = [float(x) for x in sys.argv[i + 1:]]
    # 第 14 轮的 alpha_d (网格族) 作为扫描起点
    prev_path = _out("firstmoment", "alpha_d_v1.json")
    ad_grid_map = {}
    if os.path.exists(prev_path):
        try:
            for r in json.load(open(prev_path, encoding="utf-8")):
                if r.get("alpha_d") is not None:
                    ad_grid_map[float(r["c"])] = float(r["alpha_d"])
        except Exception:
            pass
    jobs = [(c, ad_grid_map.get(c)) for c in cs]
    rows = []
    with ProcessPoolExecutor(max_workers=min(7, len(jobs))) as ex:
        for r in ex.map(_worker, jobs):
            rows.append(r)
            print(json.dumps(r, ensure_ascii=False, default=float), flush=True)
    rows.sort(key=lambda r: r["c"])
    out = _out("firstmoment", "alpha_d_table.json")
    json.dump(rows, open(out, "w", encoding="utf-8"), indent=1,
              ensure_ascii=False, default=float)
    print("\n" + f"{'c':>5} {'a_d(网格)':>10} {'a_d(稳健)':>10} "
          f"{'1-a_d':>9} {'l_new':>9} {'来源':>6} {'u_inf':>9} {'u/l':>7}")
    for r in rows:
        if r.get("l_new") is None:
            print(f"{r['c']:>5} {'—':>10} {'—':>10} {'—':>9} {'—':>9} "
                  f"{'—':>6} {'—':>9} {'—':>7}")
            continue
        print(f"{r['c']:>5} {r['alpha_d_grid']:>10.5f} "
              f"{r['alpha_d_best']:>10.5f} {r['one_minus_alpha_d']:>9.5f} "
              f"{r['l_new']:>9.5f} {r['l_new_src']:>6} {r['u_inf']:>9.5f} "
              f"{r['window']:>7.3f}")
    print(f"\n-> {out}")


if __name__ == "__main__":
    main()
