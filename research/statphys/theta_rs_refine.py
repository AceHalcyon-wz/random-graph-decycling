# -*- coding: utf-8 -*-
"""R811/R851: θ_RS(d) 危机值精化（恒等式残差 H1噪声 vs H2真间隙 的判决实验）.

R805 发现残差 θ_RS−b 随 d 增长。R851（D-62 方法变更）：guess 依赖括号两次
确定性塌缩到 β≈13.6 伪零点（d=8 括号 [13,15] 不含真根 ~11.4，换 seed 无效，
因为守卫重试复用同一括号）。本版改为**预扫描**：s(β) 网格从低 β 向上找第一个
持续负区（真危机 = 最低 β 零点；高 β 伪零点在退火伪支上，出现在真危机之后），
括号完全数据驱动。物理性守卫（θ < b(d) 违反一阶矩下界 ⟹ 标记塌缩）保留，
重试时重新预扫描而非复用旧括号。

用法: python research/statphys/theta_rs_refine.py --d 6 [--seeds 11,22,33]
落盘: decycling_results/cavity/theta_rs_refine_d{d}.json
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from decycling import cavity as CV  # noqa: E402
from decycling.paths import out as _out  # noqa: E402
from research.statphys.regular_theta_rs import measure  # noqa: E402

B_LO = {5: 0.37844, 6: 0.42262, 7: 0.46002, 8: 0.49190,
        9: 0.51949, 10: 0.54365,
        11: 0.56506, 12: 0.58419}  # 一阶矩下界 b(d)（11/12 为 A21 首测值，R908-A 预注册守卫）


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, required=True)
    ap.add_argument("--seeds", default="11,22,33")
    ap.add_argument("--N", type=int, default=262144)
    args = ap.parse_args()
    d = args.d
    seeds = [int(x) for x in args.seeds.split(",")]

    def s_of(beta, seed):
        return measure(d, beta, args.N, 800, 80, seed)

    def find_bracket(seed):
        """s(β) 网格预扫描（8..17 步长 1），返回第一个持续负区的括号。"""
        grid = [8.0 + k for k in range(10)]
        ss = [s_of(b, seed)["s"] for b in grid]
        curve = [[float(b), float(s)] for b, s in zip(grid, ss)]
        for k in range(len(grid) - 2):
            if ss[k] > 0 and ss[k + 1] <= 0 and ss[k + 2] <= 0:
                return grid[k], grid[k + 2], curve
        for k in range(len(grid) - 1):
            if ss[k] > 0 >= ss[k + 1]:
                return grid[k], grid[k + 1], curve
        return None, None, curve

    def bisect(lo, hi, seed, iters=12):
        for _ in range(iters):
            mid = 0.5 * (lo + hi)
            r = s_of(mid, seed)
            if r["s"] > 0:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    thetas = []
    details = []
    for seed in seeds:
        lo, hi, scurve = find_bracket(seed)
        if lo is None:
            print(f"  seed={seed}: 扫描 [8,17] 无持续负区，跳过", flush=True)
            continue
        bstar = bisect(lo, hi, seed)
        r = s_of(bstar, seed)
        theta = r["e"]
        b_lo = B_LO.get(d)
        if b_lo and theta < b_lo:
            # 守卫：物理性违反 ⟹ 换 seed 重新预扫描（不复用旧括号）
            for seed2 in (seed + 101, seed + 202):
                lo2, hi2, _ = find_bracket(seed2)
                if lo2 is None:
                    continue
                bstar = bisect(lo2, hi2, seed2)
                r = s_of(bstar, seed2)
                theta = r["e"]
                if theta >= b_lo:
                    break
            print(f"  seed={seed}: 守卫触发，重扫后 θ={theta:.4f} (b={b_lo})",
                  flush=True)
        e_lo = s_of(bstar - 0.05, seed)["e"]
        e_hi = s_of(bstar + 0.05, seed)["e"]
        slope = (e_hi - e_lo) / 0.10
        budget = abs(slope) * (hi - lo) / 2.0 ** 12
        thetas.append(theta)
        details.append(dict(seed=seed, bstar=bstar, theta=theta,
                            dedge_dbeta=slope, budget=budget,
                            ring_amp=r["ring_amp"], damped=r["damped"],
                            s_curve=scurve))
        print(f"d={d} seed={seed}: β*={bstar:.4f} θ={theta:.6f} "
              f"|de/dβ|={abs(slope):.4f} 预算={budget:.2e}", flush=True)
    th = np.array(thetas)
    out = {"d": d, "theta_mean": float(th.mean()),
           "theta_stderr": float(th.std(ddof=1) / max(1, len(th) - 1) ** 0.5
                                   if len(th) > 1 else 0.0),
           "thetas": thetas, "details": details,
           "b_firstmoment": B_LO.get(d)}
    if out["b_firstmoment"]:
        out["residual"] = out["theta_mean"] - out["b_firstmoment"]
    p = _out("cavity", f"theta_rs_refine_d{d}_N{args.N}.json")
    Path(p).write_text(json.dumps(out, indent=1, ensure_ascii=False,
                                  default=float), encoding="utf-8")
    print(f"--> θ_RS({d}) = {out['theta_mean']:.6f} ± {out['theta_stderr']:.6f}"
          f"  residual vs b = {out.get('residual', float('nan')):+.6f}")
    print("->", p)


if __name__ == "__main__":
    main()
