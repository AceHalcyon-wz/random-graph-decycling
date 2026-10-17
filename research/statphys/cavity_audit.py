# -*- coding: utf-8 -*-
"""第 6 轮 · 用定理 E 审计空腔支（a1 的阻塞点）。

## 背景（第 4 轮遗留的开放问题）
第 4 轮在 ER 系综上跑空腔法，得到两组互相矛盾的数：
  (i) min-sum（零温 RS，y=0）全表：c=8 时 e_RS = 0.2096，**低于**已证下界 ℓ(8)；
  (ii) 有限 β 的 RS 种群动力学（Zhou 2013 的 ER 口径）在 c=10 上给出 e(β=16) ≈ 0.25，
       且熵 s = Φ + βe 直到 β=16.5 仍为正、无 s=0 截断点；而论文正文的 RS 熵截断
       校准目标是 c=10 → θ ≈ 0.483。
第 4 轮无法判定 (ii) 的低能支是否物理，理由是"ℓ(c) 是 φ/n 的下界，而模型能量是
伪森林能量 E_0 ≤ φ，GS 可借 c-树隐藏超额"。

## 本轮的裁决依据（定理 E，本轮新证）
定理 E 把这一条退路堵死：在 𝔾(n,c/n) 上 whp
    E_0(G)/n ≥ 1 - α*(c) - o(1)   且   0 ≤ φ(G) - E_0(G) = o(n)。
于是对**任意** β ≥ 0，精确的热力学能量密度 e(β) 满足
    e(β) ≥ E_0(G)/n ≥ ℓ(c) - o(1)   whp,   ℓ(c) = max{Ψ(c), 1-α*(c)}。
任何 Bethe / RS / 种群动力学的估计值低于 ℓ(c) - δ（δ>0 固定），即被**严格证伪**：
不是"精度不够"，而是该支不是物理支（或该近似在该 c 处失效）。

## 输出
  A. min-sum RS 的 c 网格：与 ℓ(c) 逐点对照，定位 c_RS（首个违约点 / 单调性破缺点）
  B. c=10 有限 β RS 熵扫描：e(β) 是否处处 ≥ ℓ(10)；s(β) 是否有零点
  C. 与 SA 证书 / u_∞(c) 的三方对照（表）

用法：python research/statphys/cavity_audit.py [seedmax=2]
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling import cavity as cv               # noqa: E402
from decycling import mathcore as mc             # noqa: E402
from decycling.paths import out as _out          # noqa: E402

PROD = dict(N=49152, relax=250, meas=100)        # 与第 4 轮一致, 保证可比
CS = (1.25, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0,
      5.5, 6.0, 6.5, 7.0, 7.5, 8.0, 10.0, 12.0)
BETAS = (0.5, 1.0, 2.0, 4.0, 8.0, 12.0, 16.0)


def part_a(seedmax=2, verbose=True):
    """min-sum RS (y=0) 网格 vs ℓ(c). 返回 rows."""
    if verbose:
        print("== A. min-sum RS (y=0) vs 定理 E 的硬下界 ℓ(c) =="
              f"   (N={PROD['N']}, relax={PROD['relax']}, meas={PROD['meas']}, "
              f"seeds 0..{seedmax})")
        print(f"{'c':>5} {'e_RS(mean)':>11} {'spread':>9} {'ℓ(c)':>9} "
              f"{'e_RS-ℓ':>9} {'u_∞':>9} {'判别':>10}")
    rows = []
    for c in CS:
        b = mc.bounds(c)
        ell = b["lower"]
        uinf = mc.u_fluid_extrap(c)
        es = []
        for s in range(seedmax + 1):
            r = cv.popdyn(("er", float(c)), y=0.0, seed=s, **PROD)
            es.append(float(r["e"]))
        e_mean = float(np.mean(es))
        spread = float(max(es) - min(es))
        diff = e_mean - ell
        verdict = "OK" if diff >= -1e-6 else "FALSIFIED"
        rows.append(dict(c=c, e_rs=e_mean, spread=spread, ell=ell,
                         diff=diff, u_inf=uinf, verdict=verdict,
                         seeds=es))
        if verbose:
            print(f"{c:5.2f} {e_mean:11.6f} {spread:9.2e} {ell:9.5f} "
                  f"{diff:+9.5f} {uinf:9.5f} {verdict:>10}", flush=True)
    # 单调性破缺检测 (e_RS 必须随 c 递增: 边越多, 去环集越大)
    breaks = []
    for r1, r2 in zip(rows, rows[1:]):
        if r2["e_rs"] < r1["e_rs"] - 1e-6:
            breaks.append((r1["c"], r2["c"], r1["e_rs"], r2["e_rs"]))
    if verbose:
        print("  单调性破缺区间:", breaks if breaks else "无")
    return rows, breaks


def part_b(c=10.0, seed=0, verbose=True):
    """c=10 的有限 β RS 熵扫描 vs ℓ(10)."""
    if verbose:
        print(f"\n== B. c={c} 有限 β RS 熵扫描 (定理 E 要求 e(β) ≥ ℓ) ==")
        print(f"{'β':>5} {'Φ':>10} {'e(β)':>9} {'s(β)':>9} {'e-ℓ':>9} {'判别':>10}")
    ell = mc.bounds(c)["lower"]
    rows = []
    init = None
    for beta in BETAS:
        r = cv.bp_popdyn(("er", float(c)), float(beta), seed=seed, init=init,
                         **PROD)
        init = (r["q0"], r["qR"])
        rows.append(dict(beta=float(beta), phi=float(r["phi"])))
    # e = -dΦ/dβ (与第 4 轮同口径)
    bs = np.array([r["beta"] for r in rows])
    ph = np.array([r["phi"] for r in rows])
    e = -np.gradient(ph, bs)
    s = ph + bs * e
    for r, ee, ss in zip(rows, e, s):
        r["e"] = float(ee)
        r["s"] = float(ss)
        r["diff"] = float(ee - ell)
        r["verdict"] = "OK" if ee - ell >= -1e-6 else "FALSIFIED"
        if verbose:
            print(f"{r['beta']:5.1f} {r['phi']:10.5f} {ee:9.5f} {ss:9.5f} "
                  f"{r['diff']:+9.5f} {r['verdict']:>10}", flush=True)
    return rows, ell


def part_c(verbose=True):
    """SA 证书（第 2–4 轮留档）+ u_∞ + ℓ 的三方对照."""
    path = _out("groundstate", "results.json")
    if not os.path.exists(path):
        return []
    data = json.loads(open(path, encoding="utf-8").read())
    by_c = {}
    for r in data.get("sa", []):
        if r.get("model") != "ER":
            continue
        by_c.setdefault(round(float(r["param"]), 3), []).append(r)
    if verbose:
        print("\n== C. SA 证书（历史留档） vs u_∞ vs ℓ ==")
        print(f"{'c':>5} {'SA 证书 (各 seed)':>26} {'u_∞':>9} {'ℓ':>9}")
    rows = []
    for c in sorted(by_c):
        rs = by_c[c]
        certs = [x.get("sa_deleted_frac") or x.get("deleted_frac")
                 or x.get("frac") or x.get("sa") for x in rs]
        certs = [v for v in certs if v is not None]
        row = dict(c=c, sa=certs,
                   u_inf=mc.u_fluid_extrap(c), ell=mc.bounds(c)["lower"])
        rows.append(row)
        if verbose:
            cs = ", ".join(f"{v:.4f}" for v in certs) or "(字段缺失)"
            print(f"{c:5.2f} {cs:>26} {row['u_inf']:9.5f} {row['ell']:9.5f}")
    return rows


def main():
    args = dict(a.split("=") for a in sys.argv[1:] if "=" in a)
    seedmax = int(float(args.get("seedmax", 2)))
    t0 = time.time()
    rows_a, breaks = part_a(seedmax=seedmax)
    rows_b, ell10 = part_b()
    rows_c = part_c()
    out = _out("cavity", "cavity_audit.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(dict(rows_a=rows_a, monotonic_breaks=breaks,
                       rows_b=rows_b, ell_c10=ell10, rows_c=rows_c,
                       params=dict(PROD=PROD, CS=list(CS),
                                   BETAS=list(BETAS))),
                  fh, ensure_ascii=False, indent=1)
    print(f"\nsaved: {out}   ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
