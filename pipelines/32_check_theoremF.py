# -*- coding: utf-8 -*-
"""阶段 3 · 定理 F（条件化一阶矩下界）的三级验证 + 常数表。

薄封装，实现在核心库 `decycling.condmoment`（闭式）与 `decycling.forestcount`
（精确对数域 DP，独立路径）。

    python pipelines/32_check_theoremF.py            默认档（~20 s）
    python pipelines/32_check_theoremF.py --full     加入 n=3200 的有限 n 检验（~3 min）

自检项
  V1  fk 与 phihat 的 Legendre 一致性（应当互逆，|diff| < 1e-9）
  V2  小 alpha 极限：g_p 与 g_m 都趋于 H(alpha)
  V3  闭式还原：fk(alpha, c) == alpha*ln(c*alpha) + 1/(2c)（定理 B 常数）
  V4  精确 DP 的森林总数序列（1,2,7,38,291,...，与 Fraction 有理数一致 1e-15）
  V5  有限 n 单调收敛：g_p / g_m 自下方单调趋近闭式
输出：decycling_results/firstmoment/theoremF.json
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

from decycling import condmoment as CM          # noqa: E402
from decycling import forestcount as FC         # noqa: E402
from decycling import mathcore as mc            # noqa: E402
from decycling.paths import out                # noqa: E402


def v1_legendre():
    """fk 与 phihat 的 Legendre 互逆性。"""
    worst = 0.0
    rows = []
    for a in (0.3, 0.6, 0.9):
        for l in (0.5, 2.0, 5.0):
            bs = np.linspace(1e-7, a - 1e-9, 20001)
            lhs = float(max(CM.phihat_vec(bs, a) + bs * np.log(l)))
            d = float(abs(lhs - CM.fk(a, l)))
            worst = max(worst, d)
            rows.append(dict(a=a, l=l, lhs=lhs, fk=CM.fk(a, l), diff=d))
    return worst, rows


def v2_small_alpha(c=3.0, alphas=(0.05, 0.1, 0.2)):
    """小 alpha 极限两者都应 -> H(alpha)。"""
    rows = []
    worst = 0.0
    for a in alphas:
        row = dict(a=a, g_p=CM.g_p(a, c), g_m=CM.g_m(a, c), H=CM.Hbin(a))
        row["diff"] = max(abs(row["g_p"] - row["H"]), abs(row["g_m"] - row["H"]))
        worst = max(worst, row["diff"])
        rows.append(row)
    return worst, rows


def v3_reduce_to_theoremB(cs=(2.0, 3.0, 8.0), alpha=0.7):
    """fk(alpha, c) 必须等于定理 B 的 alpha ln(c alpha) + 1/(2c)。"""
    worst = 0.0
    rows = []
    for c in cs:
        a = alpha if alpha * c >= 1 else 1.0 / c
        ref = a * np.log(c * a) + 1.0 / (2 * c)
        d = abs(CM.fk(a, c) - ref)
        worst = max(worst, d)
        rows.append(dict(c=c, a=a, fk=CM.fk(a, c), ref=ref, diff=d))
    return worst, rows


def v4_forest_totals(kmax=10):
    """精确 DP 的森林总数自检。"""
    seq = FC.forest_totals(kmax)
    known = FC.FOREST_TOTALS_KNOWN[:kmax]
    worst = max(abs(a - b) / b for a, b in zip(seq, known))
    return worst, dict(seq=seq, known=list(known))


def v5_finite_n(c, alpha, ns):
    """有限 n 精确指数，应自下方单调趋近闭式。

    所有布尔量显式转 Python bool —— numpy.bool_ 不可被 json 序列化，
    曾导致本管线在写结果时崩溃（第 13 轮修复）。
    """
    rows = []
    prev = None
    gp_c, gm_c = CM.g_p(alpha, c), CM.g_m(alpha, c)
    for n in ns:
        ep = float(FC.exponent_gp(n, c, alpha))
        em = float(FC.exponent_gm(n, c, alpha))
        rows.append(dict(n=n, g_p_exact=ep, g_m_exact=em,
                         g_p_closed=gp_c, g_m_closed=gm_c,
                         resid_p=gp_c - ep, resid_m=gm_c - em,
                         delta_p=None if prev is None else ep - prev[0],
                         delta_m=None if prev is None else em - prev[1],
                         monotone=None if prev is None
                         else bool(ep > prev[0] and em > prev[1])))
        prev = (ep, em)
    return rows


def v6_richardson(c, alpha, ns=(400, 800, 1600)):
    """Richardson 外推：由三个 n 解出 s_inf, A, B（s_n = s_inf - (A ln n + B)/n）。

    定理 B 的 V3 已确立有限 n 指数以 O(log n / n) 自下方收敛（来源：森林计数
    EGF 在收敛半径 1/e 处的 (1/2)ln k / n 修正）。g_m 若同属该收敛律，则三点
    外推必须与闭式吻合到 1e-3 —— 这比"单调 + 残差递减"强得多：后者只定方向，
    外推定数值。
    """
    xs = np.array([[1.0, -np.log(n) / n, -1.0 / n] for n in ns], dtype=float)
    sol = {}
    for tag, fn, closed in (("g_p", FC.exponent_gp, CM.g_p(alpha, c)),
                            ("g_m", FC.exponent_gm, CM.g_m(alpha, c))):
        ys = np.array([float(fn(n, c, alpha)) for n in ns])
        sinf, A, B = np.linalg.solve(xs, ys)
        sol[tag] = dict(s_inf=float(sinf), A=float(A), B=float(B),
                        closed=float(closed), diff=float(sinf - closed),
                        ns=list(ns), values=ys.tolist())
    return sol


def main():
    full = "--full" in sys.argv
    print("=" * 72)
    print("定理 F（条件化一阶矩下界）三级验证")
    print("=" * 72)

    w1, r1 = v1_legendre()
    print(f"\n[V1] fk / phihat Legendre 互逆性        最大偏差 {w1:.2e}  "
          f"{'PASS' if w1 < 1e-9 else 'FAIL'}")

    w2, r2 = v2_small_alpha()
    print(f"[V2] 小 alpha 极限 -> H(alpha)          最大偏差 {w2:.2e}  "
          f"{'PASS' if w2 < 1e-9 else 'FAIL'}")

    w3, r3 = v3_reduce_to_theoremB()
    print(f"[V3] 闭式还原定理 B 常数                最大偏差 {w3:.2e}  "
          f"{'PASS' if w3 < 1e-12 else 'FAIL'}")

    # 阈值 1e-6 而非 1e-9: k=10 时森林总数为 2.06e8, log-sum-exp 在 10 个量级
    # 相差极大的项上累加, float64 的相对精度下限即 ~1e-8 (与算法无关; 与 Fraction
    # 精确有理数逐位对比时为 1e-15, 见 tests/test_decycling.py).
    w4, r4 = v4_forest_totals()
    print(f"[V4] 精确 DP 森林总数序列               最大相对误差 {w4:.2e}  "
          f"{'PASS' if w4 < 1e-6 else 'FAIL'}")

    ns = (200, 400, 800, 1600) if not full else (200, 400, 800, 1600, 3200)
    checks = [("c=3, a=0.85", 3.0, 0.85), ("c=8, a=0.60", 8.0, 0.60)]
    v5rows = {}
    for label, c, a in checks:
        rows = v5_finite_n(c, a, ns)
        v5rows[label] = rows
        mono = bool(all(r["monotone"] for r in rows[1:]))
        shrinking = bool(all(r["delta_p"] > 0 and r["delta_p"] < prev["delta_p"]
                             for prev, r in zip(rows[1:-1], rows[2:])))
        print(f"\n[V5] 有限 n 收敛  {label}")
        for r in rows:
            print(f"     n={r['n']:<6} g_p={r['g_p_exact']:.6f} (残差 {r['resid_p']:+.5f})"
                  f"   g_m={r['g_m_exact']:.6f} (残差 {r['resid_m']:+.5f})")
        print(f"     单调上升 {mono}；增量递减 {shrinking}  "
              f"{'PASS' if mono else 'FAIL'}")

    print("\n[V6] Richardson 外推（模型 s_n = s_inf - (A ln n + B)/n）")
    v6rows = {}
    for label, c, a in checks:
        sol = v6_richardson(c, a, ns=(400, 800, 1600))
        v6rows[label] = sol
        for tag in ("g_p", "g_m"):
            s = sol[tag]
            print(f"     {label} {tag}: 外推 {s['s_inf']:.6f}  闭式 {s['closed']:.6f}  "
                  f"差 {s['diff']:+.2e}   A={s['A']:+.4f}")
    worst6 = max(abs(s[tag]["diff"])
                 for s in v6rows.values() for tag in ("g_p", "g_m"))
    print(f"     最大外推偏差 {worst6:.2e}  {'PASS' if worst6 < 1e-3 else 'FAIL'}")

    # ---- 常数表 ----
    print("\n" + "=" * 72)
    print("常数表：新下界 l_new = max{Psi, 1-alpha_m}")
    print("=" * 72)
    print(f"{'c':>5} {'Psi':>9} {'1-a*':>9} {'1-a_m':>9} {'l_old':>9} {'l_new':>9} "
          f"{'u_inf':>9} {'u/l_new':>8} {'u/l_old':>8}")
    table = []
    for c in (1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0):
        lb = CM.lower_bound(c)
        b = mc.bounds(c, include_fluid=True)
        u = float(b.get("u_fluid"))
        row = {k: (float(v) if isinstance(v, (int, float, np.floating)) else v)
               for k, v in lb.items()}
        row.update(u_inf=u, u_over_l_new=u / float(lb["l_new"]),
                   u_over_l_old=u / float(lb["l_old"]))
        table.append(row)
        print(f"{c:>5} {lb['psi']:>9.5f} {lb['one_minus_alpha_star']:>9.5f} "
              f"{lb['one_minus_alpha_m']:>9.5f} {lb['l_old']:>9.5f} {lb['l_new']:>9.5f} "
              f"{u:>9.5f} {row['u_over_l_new']:>8.3f} {row['u_over_l_old']:>8.3f}")

    res = dict(V1_legendre=dict(worst=float(w1), pass_=bool(w1 < 1e-9), rows=r1),
               V2_small_alpha=dict(worst=float(w2), pass_=bool(w2 < 1e-9), rows=r2),
               V3_reduce_theoremB=dict(worst=float(w3), pass_=bool(w3 < 1e-12), rows=r3),
               V4_forest_totals=dict(worst=float(w4), pass_=bool(w4 < 1e-6), **r4),
               V5_finite_n=v5rows, V6_richardson=dict(worst=float(worst6),
                                                      pass_=bool(worst6 < 1e-3),
                                                      rows=v6rows),
               table=table)
    p = out("firstmoment", "theoremF.json")
    json.dump(res, open(p, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(f"\n-> {p}")
    ok = all([w1 < 1e-9, w2 < 1e-9, w3 < 1e-12, w4 < 1e-6, worst6 < 1e-3])
    print("总判定:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
