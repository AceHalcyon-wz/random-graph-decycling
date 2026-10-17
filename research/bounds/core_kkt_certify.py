# -*- coding: utf-8 -*-
"""R803: 2-核条件化一阶矩的边界 KKT 认证（R58 遗留前置，锁表前必做）.

对核剖面 P_j = Poisson(λ)|{j≥2}（均值 d̄_C = 2m₂/n₂）运行定理 G 机器：
  1. g_d_sup（FOC 一致族为主源）在核剖面二分求根 β_d(core)；
  2. boundary_kkt_certify（解析闭式梯度 + 乘子符号 + 全局多起点）
     认证该根处的候选最优解；
  3. α_d(2核) = n₂·β + (1−n₂)，与定理 G / θ_RS 对照。

用法: python research/bounds/core_kkt_certify.py [--c 3,4,6] [--quick]
"""
import json
import math
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from decycling.paths import out as _out  # noqa: E402
from decycling.graphthy import mathcore as mc  # noqa: E402
from decycling.combinatorics import degcond as DG  # noqa: E402


def core_profile(c, Q=30):
    ac = mc.analytic_core(c)
    lam, n2, m2 = ac["lam"], ac["n2"], ac["m2"]
    dbar = 2.0 * m2 / n2
    q = list(range(Q + 1))
    lg = [math.lgamma(i + 1) for i in q]
    p = [math.exp(-lam + j * math.log(lam) - lg[j]) for j in q]
    tot = sum(p[2:])
    P = [0.0, 0.0] + [x / tot for x in p[2:]]
    import numpy as np
    return dict(c=c, lam=lam, n2=n2, m2=m2, dbar=dbar, P=np.asarray(P))


def main():
    args = sys.argv[1:]
    quick = "--quick" in args
    cs = [3.0, 4.0, 6.0]
    if "--c" in args:
        cs = [float(x) for x in args[args.index("--c") + 1].split(",")]

    theta_rs = {3.0: 0.13479925127958434, 4.0: 0.212890624, 6.0: 0.334516816}
    rows = []
    for c in cs:
        t0 = time.time()
        info = core_profile(c)
        P, dbar, n2 = info["P"], info["dbar"], info["n2"]

        # --- 1. 二分求根（g_d_sup，核剖面） ---
        def rate(b, warm=None):
            v, _g, _d, _bp, info = DG.g_d_foc(
                b, dbar, Q=len(P) - 1, pi=P, n_rand=8, warm=True,
                warm_state=warm, return_details=True)
            return float(v), (info.get("state") if info is not None else None)

        # 初始括号：从 break-even 判据向两侧扩
        a_d_full = {3.0: 0.8758404238665543, 4.0: 0.80055, 6.0: 0.68496}[c]
        b_be = (a_d_full - (1 - n2)) / n2
        lo = max(0.05, b_be - 0.05)
        hi = min(0.999, b_be + 0.02)
        vl, state = rate(lo)
        vh, state = rate(hi)
        tries = 0
        while vl < 0 and tries < 6:
            lo /= 1.15
            vl, state = rate(lo)
            tries += 1
        tries = 0
        while vh > 0 and hi < 0.999 and tries < 6:
            hi = min(0.999, hi + 0.02)
            vh, state = rate(hi)
            tries += 1
        if not (vl > 0 > vh):
            rows.append(dict(c=c, verdict="BRACKET_FAIL", lo=lo, hi=hi,
                             vl=vl, vh=vh))
            print(f"c={c}: 括号失败 [{lo:.4f},{hi:.4f}] {vl:+.4f}/{vh:+.4f}",
                  flush=True)
            continue
        for _ in range(11):
            mid = 0.5 * (lo + hi)
            vm, state = rate(mid, state)
            if vm > 0:
                lo = mid
            else:
                hi = mid
        bdc = 0.5 * (lo + hi)

        # --- 2. KKT 认证（核剖面） ---
        cert = DG.boundary_kkt_certify(
            alpha=bdc, c=dbar, Q=len(P) - 1, pi=P,
            n_dir=60 if quick else 300, global_starts=0 if quick else 24,
            quick_grid=False)
        act = cert.get("active", {})
        a2 = n2 * bdc + (1 - n2)
        ell2 = 1 - a2
        ellG = 1 - a_d_full
        row = dict(
            c=c, lam=info["lam"], n2=n2, dbar_core=dbar,
            beta_d_core=bdc, break_even=b_be,
            alpha_d_2core=a2, ell_2core=ell2,
            ell_theoremG=ellG, theta_rs=theta_rs.get(c),
            gain=ell2 - ellG,
            kkt=cert, verdict=cert.get("verdict"),
            secs=round(time.time() - t0, 1),
        )
        rows.append(row)
        print(f"c={c}: β_d(core)={bdc:.6f} (break-even {b_be:.6f})  "
              f"ℓ(2核)={ell2:.6f} vs 定理G {ellG:.6f} "
              f"(增益 {ell2-ellG:+.6f})  KKT={cert.get('verdict')} "
              f"cap_active={act.get('cap_active')} "
              f"gain={cert.get('max_gain_numeric', 0):.1e} "
              f"({row['secs']}s)", flush=True)
        if cert.get("fail_notes"):
            print("   notes:", cert["fail_notes"][:3], flush=True)

    outp = _out("firstmoment", "core_kkt_certify.json")
    Path(outp).write_text(json.dumps(rows, indent=1, ensure_ascii=False,
                                     default=float), encoding="utf-8")
    ok = all(r.get("verdict") == "PASS" for r in rows if "verdict" in r)
    print(f"\n总判定: {'PASS' if ok else 'FAIL'}  -> {outp}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
