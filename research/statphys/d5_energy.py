# -*- coding: utf-8 -*-
"""R686: d=5 正则图有限 β RS 能量 e(β) 曲线 —— θ_RS(5)=0.37838 从上方趋近的确认。

族顶(d=5)=3/8=0.375, θ_RS(5)=0.37838(R351 β*≈15.6)。测 e(β) 于 β=10..18,
看能量如何从上方趋近 θ_RS, 危机(熵 s=0)发生于何处。
用法: python research/statphys/d5_energy.py
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.statphys.cavity import popdyn_rs
from decycling.paths import out as out_path


def main():
    d = 5
    model = ("reg", d)
    res = {}
    for beta in (10, 12, 14, 15, 16, 17, 18):
        try:
            r = popdyn_rs(model, beta, N=65536, seed=0)
            print(f"β={beta}: e={r['e']:.5f} s={r['s']:.5f} ring_free={r['ring_free']}")
            res[str(beta)] = {"e": float(r['e']), "s": float(r['s']),
                              "ring_free": bool(r['ring_free'])}
        except Exception as ex:
            print(f"β={beta}: 失败 {ex}")
    p = out_path("cavity", "d5_energy.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
