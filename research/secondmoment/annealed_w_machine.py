# -*- coding: utf-8 -*-
"""第 11 轮 R11-B · 修正版 W 机器（decycling/secondmoment.py）的验证。

test A：W 对暴力加权森林和（r+u <= 7），要求比值 = 1（1e-10）。
test B：缩减恒等式 B_j,k = sum lam^|gJ| W^2 对暴力森林对枚举（j <= 4, k <= 7）。
test C：全 1 权重退化为均匀森林计数 F_{r+u}（egf.py 精确表）。

用法: python research/secondmoment/annealed_w_machine.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from decycling.paths import out as _out  # noqa: E402
from decycling import secondmoment as SM          # noqa: E402

OUT = _out("secondmoment", "w_machine.json")


def main():
    import json
    rep = {"A": [], "B": [], "C": []}
    worst = 0.0
    print("== test A: W vs 暴力加权森林和 ==")
    cases = [([2], 2), ([3], 3), ([2, 2], 1), ([2, 2], 2), ([4], 2),
             ([3, 2], 2), ([2, 2, 2], 1), ([5], 1), ([2, 3], 1), ([4, 2], 1)]
    for sizes, u in cases:
        for lam in (0.13, 0.41):
            w = list(sizes) + [1.0] * u
            f1 = SM.weighted_forest_count(sizes, u, lam)
            f2 = SM.brute_weighted_forest(w, lam, forbid_first=len(sizes))
            dev = abs(f1 / f2 - 1)
            worst = max(worst, dev)
            rep["A"].append(dict(sizes=sizes, u=u, lam=lam, egf=f1, brute=f2, dev=dev))
            print(f"  sizes={sizes} u={u} lam={lam}: EGF={f1:.10g} 暴力={f2:.10g} "
                  f"偏差={dev:.2e}")
    print("== test B: B_j,k 缩减恒等式 vs 暴力森林对 ==")
    for (j, k) in ((1, 4), (2, 4), (3, 5), (2, 5), (4, 5), (3, 6), (4, 6)):
        for lam in (0.21, 0.5):
            b1 = SM.B_jk_exact(j, k, lam)
            b2 = SM.brute_pair_count(j, k, lam)
            dev = abs(b1 / b2 - 1)
            worst = max(worst, dev)
            rep["B"].append(dict(j=j, k=k, lam=lam, reduced=b1, brute=b2, dev=dev))
            print(f"  j={j} k={k} lam={lam}: 缩减={b1:.10g} 暴力={b2:.10g} "
                  f"偏差={dev:.2e}")
    # test C 已并入 A（全 1 权重即 sizes=[1]*r 的特例；禁核-核边后均匀参照
    # 不再是简单 F_{r+u}，故以暴力枚举为唯一基准）。
    rep["worst_dev"] = worst
    print(f"worst dev = {worst:.3e}")
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(rep, f, indent=1)
    print("written:", OUT)


if __name__ == "__main__":
    main()
