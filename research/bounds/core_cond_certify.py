# -*- coding: utf-8 -*-
"""R405-R407: 2-核条件化一阶矩的边界 KKT 认证（R58 的前置，升锁定表的前置条件）.

背景（权威文档 §2.5 / 附录 A R58）:
  引理（边际自由）: G − C（C = 2-核）是森林，且每棵树恰以 1 条边挂在 C 上
      ⟹ f(G) = f(C) + (n − n2·n)  (精确)
  一阶矩阈值:  α_d(2核) = n2·β_d(core) + (1 − n2),
  其中 β_d(core) = 核自身度剖面 P_j = Poisson(λ)|_{j≥2} 上度条件化一阶矩（定理 G 机器）
  的阈值根（FOC 一致族 g_d_foc 符号翻转点）。
  R58 实测: c=3 → β_d(core)=0.83594 ⟹ α_d(2核)=0.873253 ⟹ ℓ(2核)=0.126747
            （较定理 G 的 0.124160 提升 +0.00259）。
  **R58 遗留前置**: FOC 族对核剖面的"决定性来源"地位沿用 R21（全图 Poisson(c)）认证，
  核剖面上的**边界 KKT 认证未做** —— 本脚本补齐该认证（路径 A 解析 + 路径 B 探针 +
  路径 C 全局多起点），通过后 ℓ(2核) 方可升入 §0 锁定常数表。

用法: python research/bounds/core_cond_certify.py [--c 3,4,6] [--global 6] [--dir 40]
"""
import sys, os, json, math, time, argparse
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import numpy as np
from decycling.graphthy import mathcore as mc
from decycling.combinatorics import degcond as DG
from decycling.paths import out as _out

Q = 30


def core_profile(c, Q=Q):
    ac = mc.analytic_core(c)
    lam, n2, m2 = ac['lam'], ac['n2'], ac['m2']
    dbar = 2.0 * m2 / n2
    q = np.arange(Q + 1, dtype=float)
    lp = -lam + q * math.log(lam) - np.array([math.lgamma(i + 1) for i in range(Q + 1)])
    p = np.exp(lp)
    P = np.zeros(Q + 1)
    P[2:] = p[2:]
    P /= P.sum()
    return lam, n2, dbar, P


def beta_d_core(c, Q=Q, lo=0.70, hi=0.95, iters=16, warm=True):
    """FOC 符号翻转二分 → beta_d(core)."""
    lam, n2, dbar, P = core_profile(c, Q)
    state = None
    v_lo, _g, _d, _bp, info = DG.g_d_foc(lo, dbar, Q=Q, pi=P, n_rand=8, warm=warm,
                                         return_details=True)
    state = info.get('state') if info else None
    v_hi, _g, _d, _bp, info = DG.g_d_foc(hi, dbar, Q=Q, pi=P, n_rand=8, warm=warm,
                                         warm_state=state, return_details=True)
    state = info.get('state') if info else state
    if not (v_lo > 0 > v_hi):
        return {"ok": False, "v_lo": float(v_lo), "v_hi": float(v_hi),
                "lam": lam, "n2": n2, "dbar": dbar}
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        vm, _g, _d, _bp, info = DG.g_d_foc(mid, dbar, Q=Q, pi=P, n_rand=8, warm=warm,
                                           warm_state=state, return_details=True)
        state = info.get('state') if info else state
        if vm > 0:
            lo = mid
        else:
            hi = mid
    beta = 0.5 * (lo + hi)
    return {"ok": True, "beta_d_core": beta, "lam": lam, "n2": n2, "dbar": dbar,
            "bracket": [lo, hi]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--c", type=str, default="3")
    ap.add_argument("--global", dest="gstarts", type=int, default=6)
    ap.add_argument("--dir", dest="ndir", type=int, default=40)
    ap.add_argument("--no-cert", action="store_true")
    a = ap.parse_args()
    cs = [float(x) for x in a.c.split(",")]

    theta_rs = {1.5: 0.01339, 2: 0.04925, 3: 0.13480, 4: 0.21289, 6: 0.33452,
                8: 0.41882, 10: 0.48370}
    res = {"meta": {"Q": Q, "global_starts": a.gstarts, "n_dir": a.ndir}, "rows": {}}
    for c in cs:
        t0 = time.time()
        r = beta_d_core(c, Q=Q)
        if not r["ok"]:
            res["rows"][str(c)] = r
            print(f"c={c}: 括号失败 {r['v_lo']:+.5f}/{r['v_hi']:+.5f}", flush=True)
            continue
        beta, n2 = r["beta_d_core"], r["n2"]
        alpha2 = n2 * beta + (1 - n2)
        ell2 = 1 - alpha2
        lam, n2, dbar, P = core_profile(c, Q)
        cert = None
        if not a.no_cert:
            _v, _g, _d, _bp, info = DG.g_d_foc(beta, dbar, Q=Q, pi=P, n_rand=8,
                                               warm=True, return_details=True)
            st = info.get("state") if info else None
            cert = DG.boundary_kkt_certify(beta, dbar, Q=Q, pi=P, x=st,
                                           n_dir=a.ndir, seed=1,
                                           global_starts=a.gstarts)
        # 定理 G（全图 Poisson(c)）对照
        aG = None
        try:
            aG = float(DG.alpha_d_sup(c, Q=min(40, Q)))
        except Exception as e:  # pragma: no cover
            aG = None
        row = dict(r)
        row.update({
            "alpha_d_2core": alpha2, "ell_2core": ell2,
            "alpha_d_theoremG": aG,
            "ell_theoremG": (None if aG is None else 1 - aG),
            "gain": (None if aG is None else ell2 - (1 - aG)),
            "theta_rs": theta_rs.get(c),
            "gap_to_theta": (None if theta_rs.get(c) is None
                             else theta_rs[c] - ell2),
            "cert": cert,
            "seconds": round(time.time() - t0, 1),
        })
        res["rows"][str(c)] = row
        cp = cert.get("pass") if isinstance(cert, dict) else None
        print(f"c={c}: beta_core={beta:.6f} alpha2={alpha2:.6f} ell2={ell2:.6f} "
              f"(定理G {row['ell_theoremG']}) 增益={row['gain']} 距theta={row['gap_to_theta']} "
              f"cert={cp}  [{row['seconds']}s]", flush=True)

    p = _out("firstmoment", "core_cond_certify.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1, default=str)
    print("落盘", p, flush=True)


if __name__ == "__main__":
    main()
