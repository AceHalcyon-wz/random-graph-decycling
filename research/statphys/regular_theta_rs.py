# -*- coding: utf-8 -*-
"""第 173 轮 · 正则图 θ_RS(d) 定表（定理 E′ 下界机器移植到 M2 系综）。

## 动机
定理 E′（E₀ ≥ θ_Bethe，伪森林 cover 封闭 + Ruozzi admissibility，**对任意图严格**）
与 φ ≥ E₀（森林 ⊆ 伪森林）合给 φ(G)/n ≥ θ_Bethe(G)/n → θ_RS(系综)。ER 侧已定表
（θ_RS=0.13480 > ℓ=0.12416，缺口 0.008 = 图间涨落）。本脚本把同一机器搬到
d-正则图，测 θ_RS(d) 并对照一阶矩 b(d)（finiten/regular_firstmoment_b.json），
检验"正则图无度涨落 ⟹ θ_RS(d) ≈ b(d)（一阶矩精确）"这一机制猜想。

## 协议（复用 theta_rs_authoritative 的分布级阻尼 + 环验证口径）
1. 粗扫 β ∈ {4,6,8,10,12,14,16}，popdyn_rs(("rr", d), β, adapt=True)。
2. 熵危机（s 符号变化）→ 二分到 Δβ/64，终点精测。
3. 无熵危机（s 到 β=16 仍正，d=4）→ 零温双口径（β=16 的 e 与 min-sum y=0）。

用法: python research/statphys/regular_theta_rs.py --d <d>   (单 d 碎片)
      python research/statphys/regular_theta_rs.py --merge
"""
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out as _out          # noqa: E402
from decycling import cavity as CV               # noqa: E402

OUT = _out("cavity", "regular_theta_rs.json")

# 一阶矩 b(d) 与定理 A 特例（对照，见 finiten/regular_firstmoment_b.json）
B_FIRSTMOMENT = {4: 0.33333, 5: 0.37844, 6: 0.42262, 7: 0.46002,
                 8: 0.49190, 9: 0.51949, 10: 0.54365}
B_THEOREMA = {4: 1 / 3, 6: 0.4, 8: 3 / 7, 10: 4 / 9}

SCAN_BETAS = [4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0, 24.0, 28.0]


def measure(d, beta, N, relax, meas, seed):
    r = CV.popdyn_rs(("rr", d), beta, N=N, relax=relax, meas=meas,
                     seed=seed, adapt=True)
    return dict(beta=float(beta), e=r["e"], s=r["s"], spread=r["spread"],
                ring_amp=r["ring"]["amp"], ring_alt=r["ring"]["alternation"],
                dkeep=r["dkeep"], damped=bool(r["damped"]),
                ring_free=bool(r["ring_free"]))


def job_d(d):
    rows = []
    for b in SCAN_BETAS:
        m = measure(d, b, N=65536, relax=500, meas=50, seed=11)
        rows.append(m)
        # 高 β 环伪影出现且熵已负才停（crisis 定位需要 s 的符号变化；
        # e<0.3 但 s>0 时须继续扫描——d=7/9 的危机在 β>16，R805 教训）
        if m["e"] < 0.3 and b >= 14 and m["s"] <= 0:
            break

    crisis = False
    theta = bstar = None
    for m0, m1 in zip(rows, rows[1:]):
        if m0["s"] > 0 >= m1["s"]:
            crisis = True
            lo, hi = m0["beta"], m1["beta"]
            for _ in range(6):
                bm = 0.5 * (lo + hi)
                r = measure(d, bm, N=131072, relax=700, meas=60, seed=22)
                if r["s"] > 0:
                    lo = bm
                else:
                    hi = bm
            bstar = 0.5 * (lo + hi)
            r = measure(d, bstar, N=131072, relax=900, meas=80, seed=33)
            theta = r["e"]
            rows.append(r)
            break

    out = dict(d=d, crisis=crisis, scan=rows)
    if crisis:
        out.update(theta_rs=theta, beta_star=bstar)
    else:
        # 无熵危机：零温双口径（β=16 的 e 与 min-sum y=0 多种子）
        r = measure(d, 16.0, N=131072, relax=900, meas=80, seed=33)
        ms = [CV.popdyn(("rr", d), y=0.0, N=65536, relax=600, meas=80,
                        seed=sd)["e"] for sd in (0, 1, 2)]
        out.update(theta_rs=r["e"], beta_star=None, minsum=[float(v) for v in ms])
    out.update(b_firstmoment=B_FIRSTMOMENT.get(d),
               b_theoremA=B_THEOREMA.get(d))
    return out


if __name__ == "__main__" and "--d" in sys.argv:
    i = sys.argv.index("--d")
    dval = int(sys.argv[i + 1])
    t0 = time.time()
    r = job_d(dval)
    frag = _out("cavity", f"regular_theta_rs_d{dval}.json")
    with open(frag, "w", encoding="utf-8") as f:
        json.dump(r, f, indent=1, ensure_ascii=False, default=float)
    th = r["theta_rs"]
    print(f"d={dval} theta_RS={th:.5f} beta*={r['beta_star']} "
          f"crisis={r['crisis']} b_first={r['b_firstmoment']:.5f} "
          f"b_theoA={r['b_theoremA']:.4f} -> {frag} ({time.time()-t0:.0f}s)")
    sys.exit(0)


def merge():
    ds = [4, 6, 8, 10]
    rows, missing = [], []
    for d in ds:
        p = _out("cavity", f"regular_theta_rs_d{d}.json")
        if not os.path.exists(p):
            missing.append(d)
            continue
        with open(p, encoding="utf-8") as f:
            rows.append(json.load(f))
    rows.sort(key=lambda r: r["d"])
    out = dict(fragments=[r["d"] for r in rows], theta=rows, missing=missing)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, ensure_ascii=False, default=float)
    print(f"{'d':>4}{'theta_RS':>10}{'beta*':>8}{'b_first':>10}{'b_theoA':>9}{'Δ=b-θ':>9}")
    for r in rows:
        th = r["theta_rs"]
        bf = r["b_firstmoment"]
        bt = r["b_theoremA"]
        bs = f"{r['beta_star']:8.2f}" if r.get("beta_star") else f"{'∞(零温)':>8}"
        print(f"{r['d']:>4}{th:>10.5f}{bs}{bf:>10.5f}{bt:>9.4f}{bf-th:>+9.5f}")
    print(f"\n合并 {len(rows)} 碎片 -> {OUT}" + (f"  缺失 {missing}" if missing else ""))
    return 0


if __name__ == "__main__" and "--merge" in sys.argv:
    sys.exit(merge())
