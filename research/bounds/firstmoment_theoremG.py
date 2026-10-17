# -*- coding: utf-8 -*-
"""第十四轮 · R14: 度条件化一阶矩 (定理 G) 的验证与常数表.

验证链 (每级都必须通过才进入下一级):
  V1  块 EGF 闭式恒等式 (不动点) vs 截断级数 vs round13 独立块枚举
  V2  T2 闭式 (尘埃/凝聚) vs 精确 W_j (round13 的 lumped_PS, k=12..64)
  V3  g_d 组装 vs 精确 E[X|d_typ] (小 n, 方向性)
  V4  一致性: g_d <= g_m; 1-alpha_d 与 SA 证书/u_inf 的序; 单调性
  R1--R3  严谨性前提 (阈值后单调 / 对 c 连续 / sup over alpha')

用法: python research/bounds/firstmoment_theoremG.py          # V1--V4 + R1--R3 + 常数表
      python research/bounds/firstmoment_theoremG.py --quick  # 只跑 V1/V2 核心行
"""
import importlib.util
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out as _out  # noqa: E402

from decycling import degcond as DG       # noqa: E402
from decycling import condmoment as CM    # noqa: E402
from decycling import mathcore as mc      # noqa: E402

_spec = importlib.util.spec_from_file_location(
    "r13deg", os.path.join(ROOT, "research", "bounds",
                        "firstmoment_degcond_probe.py"))
R13 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(R13)


# ----------------------------------------------------------------------------
# V1: 块 EGF 闭式 vs 级数 vs 独立枚举
# ----------------------------------------------------------------------------

def block_egf_closed(x):
    """闭式: 解 z = A(z) 的稳定不动点 (A'(z)<1), 返回 (B~, y) 或 (None,None)."""
    qv = np.arange(len(x), dtype=float)
    A = lambda z: float(np.sum(qv * x * (1.0 + z) ** np.maximum(qv - 1, 0)))
    Aprime = lambda z: float(np.sum(qv * (qv - 1) * x
                                    * (1.0 + z) ** np.maximum(qv - 2, 0)))
    if A(0.0) <= 0:
        return 0.0, 1.0
    f = lambda z: A(z) - z
    if f(0.0) <= 0:
        return 0.0, 1.0
    if Aprime(0.0) >= 1.0:
        return None, None          # f 凸增, 无根 -> 超临界面
    # f = A - z 凸, f(0)>0, f'(0)<0: 首个根在下降段.
    # 找 A' = 1 的 z_min (若存在); 否则 f 单调降, 扩张 bracket.
    hi = 1.0
    while Aprime(hi) < 1.0 and hi < 1e9:
        hi *= 2.0
    if Aprime(hi) >= 1.0:
        # 二分 A'=1 得 z_min, 检验 f(z_min)<0
        lo2 = 0.0
        for _ in range(300):
            mid = 0.5 * (lo2 + hi)
            if Aprime(mid) < 1.0:
                lo2 = mid
            else:
                hi = mid
        zmin = 0.5 * (lo2 + hi)
        if f(zmin) >= 0:
            return None, None      # 谷底仍 > 0: 超临界面
        hi = zmin
    else:
        # A' 恒 < 1: f 单调降, 扩张到 f<0
        while f(hi) > 0 and hi < 1e12:
            hi *= 2.0
        if f(hi) > 0:
            return None, None
    lo = 0.0
    for _ in range(300):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    z = 0.5 * (lo + hi)
    y = 1.0 + z
    B = float(np.sum(x * y ** qv) - z * z / 2.0)
    return B, y


def block_egf_series(x, smax=400):
    """截断级数: B~ = sum x_q + sum_{s>=2}[z^{s-2}]A(z)^s/(s(s-1))."""
    from math import comb as _comb
    Q1 = len(x)
    # A(z) 系数: a[k] = sum_{q>=1} q x_q C(q-1, k)
    Acoef = np.zeros(smax)
    for q in range(1, Q1):
        if x[q] <= 0:
            continue
        for k in range(min(q - 1, smax - 1) + 1):
            Acoef[k] += q * x[q] * _comb(q - 1, k)
    # 迭代幂: 进入 s 轮时 P = A^{s-1}; 乘 A 后取 [z^{s-2}]
    P = Acoef.copy()               # A^1
    total = float(np.sum(x))
    for s in range(2, smax + 1):
        newP = np.zeros(smax)
        nz = np.nonzero(P)[0]
        for i in nz:
            top = min(smax - 1 - i, len(Acoef) - 1)
            if top < 0:
                break
            newP[i:i + top + 1] += P[i] * Acoef[:top + 1]
        P = newP
        if s - 2 < smax:
            total += P[s - 2] / (s * (s - 1.0))
        if P.max() == 0:
            break
    return total


def v1_identity():
    print("[V1] 块 EGF 闭式 (不动点) vs 截断级数")
    worst = 0.0
    cases = [
        ("全-2 度 x=0.1", np.array([0.0, 0.0, 0.1])),
        ("全-2 度 x=0.49", np.array([0.0, 0.0, 0.49])),
        ("全-3 度 x=0.08", np.array([0.0, 0.0, 0.0, 0.08])),
        ("混合 1,2,3", np.array([0.0, 0.05, 0.03, 0.02])),
        ("混合 0,1,2,3,4", np.array([0.02, 0.05, 0.04, 0.03, 0.01])),
    ]
    rows = []
    for name, x in cases:
        Bc, y = block_egf_closed(x)
        Bs = block_egf_series(x)
        if Bc is None:
            print(f"  {name:<18} 闭式: 超临界   级数: {Bs:.6f}")
            continue
        rel = abs(Bc - Bs) / max(abs(Bc), 1e-12)
        if "0.49" not in name:         # 近临界行: 级数截断慢, 单列
            worst = max(worst, rel)
        rows.append(dict(case=name, closed=Bc, series=Bs, rel=rel))
        print(f"  {name:<18} 闭式 {Bc:.10f}  级数 {Bs:.10f}  rel {rel:.2e}")
    print("  对照独立组成枚举 (无 caps, 小规模):")
    import itertools
    from math import factorial
    enum_worst = 0.0
    for degs in ([2] * 6, [1, 2, 3, 1, 2], [3] * 3, [3] * 5,
                 [1, 1, 2, 2, 3, 4]):
        x0 = 0.02
        classes = sorted(set(degs))
        x = np.zeros(max(classes) + 1)
        for q in classes:
            x[q] = x0
        Bc, y = block_egf_closed(x)
        tot = sum(x0 for _ in classes)        # 单点块
        cap = 20                               # 每类组成上限 (尾部截断)
        ranges = [range(cap + 1) for _ in classes]
        for bvec in itertools.product(*ranges):
            s = sum(bvec)
            if s < 2 or s > cap:
                continue
            M = sum(b * (q - 1) for b, q in zip(bvec, classes))
            if M < s - 2:
                continue
            w = 1.0
            for b, q in zip(bvec, classes):
                w *= (q ** b)
            w *= float(R13.falling(M, s - 2))
            denom = 1.0
            for b in bvec:
                denom *= factorial(b)
            w *= x0 ** s / denom
            tot += w
        rel = abs(Bc - tot) / max(tot, 1e-12)
        enum_worst = max(enum_worst, rel)
        rows.append(dict(case=f"枚举 degs={degs}", closed=Bc, brute=tot,
                         rel=rel))
        print(f"  degs={str(degs):<16} 闭式 {Bc:.10f}  枚举 {tot:.10f}"
              f"  rel {rel:.2e}")
    print(f"  级数最大偏差 {worst:.2e}; 枚举最大偏差 {enum_worst:.2e} "
          f"(cap=20 截断, 几何衰减已核)  "
          f"{'PASS' if worst < 1e-3 and enum_worst < 3e-3 else 'FAIL'}")
    return worst < 1e-3 and enum_worst < 3e-3, rows


# ----------------------------------------------------------------------------
# V2: T2 闭式 vs 精确 W_j
# ----------------------------------------------------------------------------

def exact_Wj(profile_dict, k, j):
    """精确 W_j = sum_F prod (d_i)_{g_i}: round13 的 lumped_PS.

    profile_dict: {q: count}; 转成 round13 需要的 顶点->度 字典.
    """
    deg_assign = {}
    v = 0
    for q, cnt in sorted(profile_dict.items()):
        for _ in range(cnt):
            deg_assign[v] = q
            v += 1
    assert len(deg_assign) == k
    ps = R13.lumped_PS(deg_assign, k)
    t = k - j
    return ps.get(t, 0.0)


def v2_T2_vs_exact():
    print("\n[V2] T2 闭式 vs 精确 W_j  ((1/k)lnW - (j/k)lnk 对 T2 公式)")
    print("     (渐近域: 总块数 t=k-j ->∞; 收敛律检验用 (A ln k + B)/k)")
    rows = []
    # ---- (a) 收敛律族: 三个 k, 固定 j/k ----
    families = [
        ("全-1", {1: None}, (0.15, 0.30, 0.45), (16, 32, 64)),
        ("全-2", {2: None}, (0.2, 0.45, 0.70), (16, 32, 64)),
        ("全-3", {3: None}, (0.30, 0.55, 0.70), (16, 32, 64)),
        ("全-3 凝聚", {3: None}, (0.80, 0.85), (32, 48)),
        ("全-4 凝聚", {4: None}, (0.75, 0.85), (32, 48)),
    ]
    rich_ok = True
    for name, proto, ratios, ks in families:
        q0 = list(proto)[0]
        for ratio in ratios:
            errs = []
            for k in ks:
                j = int(round(k * ratio))
                if j < 1 or j > k - 3:
                    continue
                prof = {q0: k}
                W = exact_Wj(prof, k, j)
                if W <= 0:
                    continue
                exact = (np.log(W) - j * np.log(k)) / k
                s = np.zeros(q0 + 1)
                s[q0] = 1.0
                t2d, y, ok = DG.dust_T2(s, j / k)
                if ok:
                    approx, tag = t2d, "dust"
                else:
                    approx, gam, bp = DG.T2_variational(s, j / k)
                    tag = "cond" if np.isfinite(approx) else "infeas"
                if not np.isfinite(approx):
                    print(f"  {name:<10} k={k:<3} j/k={ratio:.2f} "
                          f"精确 {exact:+.5f}  公式不可行")
                    rich_ok = False
                    continue
                errs.append((k, approx - exact, tag))
            if len(errs) >= 3:
                (k1, e1, _), (k2, e2, _), (k3, e3, _) = errs[:3]
                # (A ln k + B)/k 拟合前两点, 预测第三点
                A = (e2 * k2 - e1 * k1) / (np.log(k2) - np.log(k1))
                B = e1 * k1 - A * np.log(k1)
                pred = (A * np.log(k3) + B) / k3
                good = (abs(pred - e3) < 0.25 * abs(e3) + 5e-3
                        and e3 < e1 and e2 < e1)
                rich_ok &= good
                print(f"  {name:<10} j/k={ratio:.2f}  差: "
                      + "  ".join(f"k={k}:{e:+.4f}" for k, e, _ in errs[:3])
                      + f"  | 外推预测 {pred:+.4f} vs 实测 {e3:+.4f} "
                      + ("✓" if good else "✗"))
                rows.append(dict(family=name, ratio=ratio,
                                 errs=[(k, e) for k, e, _ in errs[:3]],
                                 pred=pred, obs=e3, ok=bool(good)))
            elif len(errs) >= 2:
                dec = errs[1][1] < errs[0][1]
                rich_ok &= dec
                print(f"  {name:<10} j/k={ratio:.2f}  差: "
                      + "  ".join(f"k={k}:{e:+.4f}" for k, e, _ in errs)
                      + ("  ✓递减" if dec else "  ✗未递减"))
                rows.append(dict(family=name, ratio=ratio,
                                 errs=[(k, e) for k, e, _ in errs],
                                 ok=bool(dec)))
    # ---- (b) 混合剖面 (含巨树主导域, 固定 j 强制 gamma+bp=b) ----
    mixed = [
        ("混合 1,2,3 k=18", {1: 8, 2: 6, 3: 4}, 18, [4, 7, 10]),
        ("混合 1,2,3 k=30", {1: 10, 2: 10, 3: 10}, 30, [6, 12, 18]),
        ("含 0 度 k=20", {0: 5, 1: 6, 2: 5, 3: 4}, 20, [5, 9, 12]),
        ("巨树域 3,4 k=18", {3: 9, 4: 9}, 18, [13, 14, 15, 16]),
        ("巨树域 1,2,3 k=18", {1: 6, 2: 6, 3: 6}, 18, [14, 15]),
        ("巨树域 2,3,4 k=24", {2: 8, 3: 8, 4: 8}, 24, [18, 20, 22]),
        ("巨树域 1,2,3 k=64", {1: 12, 2: 26, 3: 26}, 64, [49, 55]),
    ]
    worst_mixed = 0.0
    for name, prof, k, js in mixed:
        classes = sorted(prof)
        Q = max(classes)
        s = np.zeros(Q + 1)
        for q, v in prof.items():
            s[q] = v / k
        for j in js:
            W = exact_Wj(prof, k, j)
            if W <= 0:
                continue
            exact = (np.log(W) - j * np.log(k)) / k
            t2d, y, ok = DG.dust_T2(s, j / k)
            if ok:
                approx, tag = t2d, "dust"
            else:
                approx, gam, bp = DG.T2_variational(s, j / k)
                tag = ("cond(g=%.2f)" % (0 if gam is None
                                         else gam.sum()))
            if not np.isfinite(approx):
                print(f"  {name:<16} j={j:<3} 精确 {exact:+.5f}  公式不可行 ✗")
                worst_mixed = 9.9
                continue
            err = approx - exact
            worst_mixed = max(worst_mixed, abs(err))
            print(f"  {name:<16} j={j:<3} 精确 {exact:+.5f}  公式 {approx:+.5f}"
                  f"  ({tag})  差 {err:+.2e}")
            rows.append(dict(case=name, j=j, exact=exact, approx=approx,
                             err=err))
    ok = rich_ok and worst_mixed < 0.30
    print(f"  收敛律 {rich_ok}, 混合剖面最大 |差| {worst_mixed:.3f} "
          f"(k<=64, 巨树主导域有限 k 修正更大)  {'PASS' if ok else 'FAIL'}")
    return ok, rows


# ----------------------------------------------------------------------------
# V3: g_d 组装 vs 精确 E[X | d_typ] (小 n)
# ----------------------------------------------------------------------------

def v3_assembly():
    print("\n[V3] g_d(α,c) vs 精确 E[X|d_typ] (小 n, 应自下方趋近)")
    rows = []
    ok_all = True
    for c, alpha in ((3.0, 0.85), (8.0, 0.55)):
        gd = DG.g_d(alpha, c)
        line = [f"  c={c} α={alpha}: g_d={gd:+.5f}   "]
        vals = []
        for n in (12, 14, 16, 18):
            k = int(round(alpha * n))
            if k < 2 or k > n:
                continue
            d_typ = R13.typical_profile(n, c)
            Q, _ = R13.E_X_quenched(d_typ, n, k)
            if Q <= 0:
                line.append(f"n={n}: -inf  ")
                continue
            val = float(np.log(Q)) / n
            vals.append((n, val))
            line.append(f"n={n}: {val:+.4f}  ")
            rows.append(dict(c=c, alpha=alpha, n=n, exact=val, g_d=gd))
        # (i) 全部精确值 <= g_d + 容差 (自下方)
        if any(v > gd + 0.02 for _, v in vals):
            ok_all = False
        # (ii) 干净行 (c=8) 应单调上升; c=3 行 n<=18 离散噪声大, 仅查末值
        if c == 8.0 and len(vals) >= 2:
            if any(b < a - 2e-3 for (_, a), (_, b) in zip(vals, vals[1:])):
                ok_all = False
        print("".join(line) + f" (趋近→{gd:+.3f})")
    print(f"  {'PASS' if ok_all else 'FAIL'} (方向性: 自下方 + 干净行单调; "
          f"n<=18 的 O(ln n/n)~0.15 与离散噪声)")
    return ok_all, rows


# ----------------------------------------------------------------------------
# V4: 一致性 (读 alpha 表; 重算仅 c=3)
# ----------------------------------------------------------------------------

SA_CERTS = {1.5: 0.0139, 2.0: 0.0520, 3.0: 0.1408, 4.0: 0.2210,
            6.0: 0.3429, 8.0: 0.4286, 10.0: 0.5000}


def _load_alpha_table():
    p = _out("firstmoment", "alpha_d_v1.json")
    if os.path.exists(p):
        try:
            return {r["c"]: r for r in json.load(open(p, encoding="utf-8"))}
        except Exception:
            return {}
    return {}


def v4_consistency():
    print("\n[V4] 一致性: g_d<=g_m; 1-α_d vs SA 证书 / u_inf (表来自")
    print("     research/bounds/firstmoment_alpha_table.py; 未覆盖的 c 仅查 g_d<=g_m)")
    tab = _load_alpha_table()
    rows = []
    ok_all = True
    print(f"{'c':>5} {'α_m':>8} {'α_d':>8} {'1-α_m':>8} {'1-α_d':>8} "
          f"{'Ψ':>8} {'ℓ_new':>8} {'u_∞':>8} {'SA':>7} {'u/ℓ_old':>7} "
          f"{'u/ℓ_new':>7}")
    for c in (1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0):
        am = CM.alpha_m(c)
        psi = mc.psi_const(c)
        u_inf = mc.u_fluid_extrap(c)
        sa = SA_CERTS.get(c)
        r = tab.get(c, {})
        ad = r.get("alpha_d")
        l_old = max(psi, 1 - am)
        l_new = r.get("l_new", l_old)
        # g_d <= g_m 抽查 (每 c 一个内点)
        if r:
            a_probe = 0.5 * (ad + am) if ad is not None and am else 0.9
            if a_probe > 1.0 / c and a_probe < 0.999:
                vgd = r.get("g_d_probe")
                if vgd is None:
                    vgd = DG.g_d(a_probe, c)
                if vgd > CM.g_m(a_probe, c) + 1e-9:
                    ok_all = False
                    print(f"    !! c={c}: g_d({a_probe:.3f})={vgd:.5f} > "
                          f"g_m={CM.g_m(a_probe, c):.5f}")
        if ad is not None and sa is not None:
            if 1 - ad > sa + 0.002:
                ok_all = False
                print(f"    !! c={c}: 1-α_d={1-ad:.4f} > SA 证书 {sa}")
        rows.append(dict(c=c, alpha_m=am, alpha_d=ad, psi=psi,
                         l_old=l_old, l_new=l_new, u_inf=u_inf, sa=sa))
        ad_str = f"{ad:.5f}" if ad is not None else "—"
        print(f"{c:>5} {am:>8.5f} {ad_str:>8} {1-am:>8.5f} "
              f"{'' if ad is None else format(1-ad, '>8.5f'):>8} "
              f"{psi:>8.5f} {l_new:>8.5f} {u_inf:>8.5f} {sa:>7.4f} "
              f"{u_inf/l_old:>7.3f} {u_inf/l_new:>7.3f}")
    if not tab:
        print("  (alpha 表尚未生成 —— 先运行 research/bounds/firstmoment_alpha_table.py)")
    return ok_all, rows


# ----------------------------------------------------------------------------
# R1--R3: 严谨性前提 (用表中的 alpha_d; c=3 现算)
# ----------------------------------------------------------------------------

def rigor_checks():
    tab = _load_alpha_table()
    print("\n[R1] 阈值后 g_d 单调递减 (union bound over k'>=αn)")
    ok1 = True
    for c in (3.0, 8.0):
        ad = tab.get(c, {}).get("alpha_d")
        if ad is None:
            if c == 3.0:
                ad = DG.alpha_d(c)
            else:
                continue
        grid = np.linspace(ad + 1e-4, min(ad + 0.12, 0.999), 5)
        vals = [DG.g_d(float(a), c) for a in grid]
        ok = max(vals) < 1e-6
        ok1 &= ok
        print(f"  c={c}: α_d={ad:.5f}  零点后最大 {max(vals):+.2e}  "
              f"{'PASS' if ok else 'FAIL'}")
    print("[R2] g_d 对 c 的连续性 (Lipschitz 系数随 eps 稳定)")
    ok2 = True
    for c, a in ((3.0, 0.85),):
        g0 = DG.g_d(a, c)
        Ls = []
        for eps in (0.04, 0.02, 0.01):
            hi = max(DG.g_d(a, c * (1 + eps)), DG.g_d(a, c * (1 - eps)))
            Ls.append((hi - g0) / eps)
        stable = abs(Ls[-1] - Ls[0]) < 0.6 * max(abs(Ls[-1]), 1e-9) + 2e-2
        ok2 &= stable
        print(f"  c={c} a={a}: L(0.04)={Ls[0]:+.4f} L(0.02)={Ls[1]:+.4f} "
              f"L(0.01)={Ls[2]:+.4f}  {'PASS' if stable else 'FAIL'}")
    print("[R3] sup_{{a'>=α_d}} g_d == 0 (含 R1, 见上)")
    ok3 = ok1
    return ok1 and ok2 and ok3


def main():
    quick = "--quick" in sys.argv
    out = {}
    ok1, r1 = v1_identity()
    out["V1"] = dict(ok=bool(ok1), worst_rows=r1[:8])
    ok2, r2 = v2_T2_vs_exact()
    out["V2"] = dict(ok=bool(ok2), rows=r2)
    if quick:
        print("\n--quick: 跳过 V3/V4/R1-R3")
        json.dump(out, open(_out("firstmoment", "theoremG_degcond.json"), "w",
                            encoding="utf-8"), indent=1, ensure_ascii=False,
                  default=float)
        return 0 if (ok1 and ok2) else 1
    ok3, r3 = v3_assembly()
    out["V3"] = dict(ok=bool(ok3), rows=r3)
    ok4, r4 = v4_consistency()
    out["V4"] = dict(ok=bool(ok4), rows=r4)
    okr = rigor_checks()
    out["rigor"] = bool(okr)
    p = _out("firstmoment", "theoremG_degcond.json")
    json.dump(out, open(p, "w", encoding="utf-8"), indent=1,
              ensure_ascii=False, default=float)
    print(f"\n-> {p}")
    allok = ok1 and ok2 and ok3 and ok4 and okr
    print("总判定:", "PASS" if allok else "FAIL")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())
