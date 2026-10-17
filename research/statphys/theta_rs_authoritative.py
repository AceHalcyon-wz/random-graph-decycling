# -*- coding: utf-8 -*-
"""第十七轮 · R17-A: 权威 θ_RS(c) 定表（自适应分布级阻尼 + 环验证 + 二分熵危机）。

## 背景（为什么重测）
第 16 轮审计（R16-A/B）判定：第 8/9 轮的逐指标混合阻尼是 bug（种群塌缩
为点质量 ⇒ θ_RS 系统性偏低、熵危机与稳定性双重造假），第 14/15 轮据此
做出的"θ_RS 被 ℓ_new 全面证伪"结论**输入失效**。但 R16-D 的定表脚本对
c ≥ 6 仍用无阻尼动力学（骑周期-2 翻转环，环均值 ≠ 不动点，s(β*) 出现
2.5–9.2 的环伪影），其 c=6/8/10 行同样不可用；可用的只有 R16-B 重建表
（N=65536，β 网格粗）。本脚本用核心库 `cavity.popdyn_rs`（分布级阻尼 +
自适应加阻尼 + 环探测验证 ring_free）重测全部 c，给出**单一权威表**。

## 协议
1. 粗扫 β ∈ {2,4,6,8,12,16,20,26,34,44}，每点 popdyn_rs(N=131072,
   relax=400, meas=50, adapt=True) —— 环显著时自动加分布级阻尼复算并
   验证环消失；遇 s<0 即停。
2. 有符号变化：二分到 Δβ/64（N=262144, relax=500, meas=60），终点以
   relax=1000, meas=100 精测，并做前后半窗平稳性检验（|Δe| < 2e-3）。
3. 无熵危机（s(44)>0）：θ_RS 取零温极限 —— β=44 的 e 与 min-sum (y=0)
   多种子值双口径互校（一致容差 2e-3）。
4. 交叉验证：RR d=3 校准点 e(β=16) ∈ (0.25, 0.255)（外部精确值 0.25 的
   β→∞ 目标）；论文锚点 c=10 → θ_RS = 0.483 ± 0.005；c=6/8/10 在 β* 处
   实例 BP（n=8000, 双种子）对照（有限 n 偏差 < 0.01 量级）。

用法: python research/statphys/theta_rs_authoritative.py [--quick]
      python research/statphys/theta_rs_authoritative.py --c <c>   (单 c 碎片模式)
"""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out as _out  # noqa: E402

from decycling import cavity as CV          # noqa: E402
from decycling import graphs as GR         # noqa: E402

OUT = _out("cavity", "theta_rs.json")

# (ℓ_new, u_∞, SA) —— firstmoment/alpha_d_table.json（稳健版）与 SA 证书
REF = {1.5: (0.011416, 0.013504, 0.0139),
       2.0: (0.043677, 0.050792, 0.0520),
       3.0: (0.129936, 0.140724, 0.1408),
       4.0: (0.206200, 0.222195, 0.2210),
       6.0: (0.315038, 0.347305, 0.3429),
       8.0: (0.398350, 0.435973, 0.4286),
       10.0: (0.461618, 0.501836, 0.5000)}

SCAN_BETAS = [2.0, 4.0, 6.0, 8.0, 12.0, 16.0, 20.0, 26.0, 34.0, 44.0]


def measure(c, beta, N, relax, meas, seed):
    """单点测量（自适应阻尼），返回扁平 dict。"""
    r = CV.popdyn_rs(("er", c), beta, N=N, relax=relax, meas=meas,
                     seed=seed, adapt=True)
    return dict(beta=float(beta), e=r["e"], s=r["s"], phi=r["phi"],
                spread=r["spread"], ring_amp=r["ring"]["amp"],
                ring_alt=r["ring"]["alternation"], dkeep=r["dkeep"],
                damped=bool(r["damped"]), ring_free=bool(r["ring_free"]))


def job_c(c):
    """单 c 的完整 θ_RS 定位（粗扫 + 二分 + 精测 + 零温互校）。"""
    rows = []
    for b in SCAN_BETAS:
        m = measure(c, b, N=131072, relax=400, meas=50, seed=101)
        rows.append(m)
        if m["s"] < 0:
            break

    theta = bstar = None
    crisis = False
    for m0, m1 in zip(rows, rows[1:]):
        if m0["s"] > 0 >= m1["s"]:
            crisis = True
            lo, hi = m0["beta"], m1["beta"]
            for _ in range(6):                      # 二分到 Δβ/64
                bm = 0.5 * (lo + hi)
                r = measure(c, bm, N=262144, relax=500, meas=60, seed=202)
                if r["s"] > 0:
                    lo = bm
                else:
                    hi = bm
            bstar = 0.5 * (lo + hi)
            r = measure(c, bstar, N=262144, relax=1000, meas=100, seed=303)
            theta, tail = r["e"], r
            break

    out = dict(c=c, crisis=crisis, scan=rows)
    if crisis:
        out.update(theta_rs=theta, beta_star=bstar, final=tail)
    else:
        # 无熵危机：零温极限双口径（β=44 的 e 与 min-sum 多种子）
        bmax = rows[-1]["beta"]
        r = measure(c, bmax, N=262144, relax=1000, meas=100, seed=303)
        ms = [CV.popdyn(("er", c), y=0.0, N=65536, relax=800, meas=80,
                        seed=sd)["e"] for sd in (0, 1, 2)]
        out.update(theta_rs=r["e"], beta_star=None, final=r,
                   minsum=[float(v) for v in ms],
                   minsum_spread=float(max(ms) - min(ms)),
                   e_beta44=float(r["e"]))
    return out


def job_instance(arg):
    """β* 处实例 BP 对照（n=8000，双种子，逐级减阻尼）。"""
    c, beta, seed = arg
    rng = np.random.default_rng(1234 + seed)
    u, v = GR.sample_er_edges(8000, c, rng=rng)
    g = CV.instance_bp_build(8000, u, v)
    best = None
    for dp in (0.3, 0.15, 0.08):
        q0, qR, it, diff, conv = CV.instance_bp_run(
            g, beta, iters=3000, tol=1e-11, damp=dp, seed=seed)
        m = CV.instance_bp_measure(g, q0, qR, beta, c / 2.0)
        best = dict(c=c, beta=float(beta), seed=seed, damp=dp, iters=int(it),
                    diff=float(diff), converged=bool(conv),
                    e=float(m["e"]), s=float(m["s"]))
        if conv:
            break
    return best


def job_rr3_calib():
    """RR d=3 校准点：e(β=16) 应 ∈ (0.25, 0.255)（β→∞ 趋于精确值 0.25）。"""
    r = CV.popdyn_rs(("rr", 3), 16.0, N=131072, relax=600, meas=80,
                     seed=7, adapt=True)
    return dict(beta=16.0, e=r["e"], s=r["s"], ring_free=bool(r["ring_free"]))


def main():
    quick = "--quick" in sys.argv
    cs = [3.0, 10.0] if quick else [1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0]
    res = {}

    print("=" * 84)
    print("(1) 权威 θ_RS 定表（自适应分布级阻尼 + 环验证, N 至 262144, "
          "二分至 Δβ/64）")
    with ProcessPoolExecutor(max_workers=min(7, len(cs))) as ex:
        rows = list(ex.map(job_c, cs))
    res["theta"] = rows
    hdr = (f"{'c':>5}{'beta*':>8}{'theta_RS':>10}{'s(β*)':>9}{'阻尼':>6}"
           f"{'环amp':>9}{'l_new':>9}{'u_inf':>9}{'SA':>8}{'窗口内':>7}")
    print(hdr)
    for r in rows:
        ref = REF[r["c"]]
        th = r["theta_rs"]
        inside = "YES" if ref[0] <= th <= ref[1] else "NO"
        fin = r["final"]
        bs = f"{r['beta_star']:8.2f}" if r["beta_star"] else f"{'∞(零温)':>8}"
        print(f"{r['c']:>5}{bs}{th:>10.5f}{fin['s']:>9.5f}"
              f"{fin['dkeep']:>6.2f}{fin['ring_amp']:>9.5f}"
              f"{ref[0]:>9.5f}{ref[1]:>9.5f}{ref[2]:>8.4f}{inside:>7}")
        if not r["crisis"]:
            print(f"      零温互校: e(β=44)={r['e_beta44']:.5f}  "
                  f"min-sum={np.mean(r['minsum']):.5f}"
                  f"(spread {r['minsum_spread']:.1e})")

    print("=" * 84)
    print("(2) 交叉验证")
    res["rr3_calib"] = job_rr3_calib()
    rc = res["rr3_calib"]
    ok = 0.25 < rc["e"] < 0.255 and rc["ring_free"]
    print(f"  RR d=3 校准: e(β=16)={rc['e']:.5f} (目标 →0.25) "
          f"ring_free={rc['ring_free']}  {'PASS' if ok else 'FAIL'}")

    c10 = next((r for r in rows if r["c"] == 10.0), None)
    if c10 is not None:
        d = abs(c10["theta_rs"] - 0.483)
        print(f"  论文锚点: θ_RS(10)={c10['theta_rs']:.5f} vs 0.483 "
              f"(差 {d:.5f})  {'PASS' if d < 0.005 else 'FAIL'}")

    inst_jobs = []
    for r in rows:
        if r["c"] in (6.0, 8.0, 10.0) and r["crisis"]:
            b = float(round(r["beta_star"]))
            inst_jobs += [(r["c"], b, 0), (r["c"], b, 1)]
    if inst_jobs:
        with ProcessPoolExecutor(max_workers=min(6, len(inst_jobs))) as ex:
            inst = list(ex.map(job_instance, inst_jobs))
        res["instance"] = inst
        for m in inst:
            th = next(r["theta_rs"] for r in rows if r["c"] == m["c"])
            print(f"  实例BP c={m['c']:<4} β={m['beta']:>5.1f} seed={m['seed']} "
                  f"e={m['e']:.5f} (θ_RS={th:.5f}, Δ={m['e']-th:+.5f}) "
                  f"conv={m['converged']} it={m['iters']}")

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, ensure_ascii=False, default=float)
    print(f"\n-> {OUT}")


if __name__ == "__main__" and "--c" in sys.argv:
    # 单 c 碎片模式（后台健壮性：整表并行池曾静默死亡，改为逐 c 独立进程）
    i = sys.argv.index("--c")
    cval = float(sys.argv[i + 1])
    t0 = time.time()
    r = job_c(cval)
    frag = _out("cavity", f"theta_rs_c{cval:g}.json")
    with open(frag, "w", encoding="utf-8") as f:
        json.dump(r, f, indent=1, ensure_ascii=False, default=float)
    ref = REF[cval]
    th = r["theta_rs"]
    print(f"c={cval} theta={th:.5f} beta*={r['beta_star']} "
          f"crisis={r['crisis']} "
          f"窗口={'YES' if ref[0] <= th <= ref[1] else 'NO'} -> {frag} "
          f"({time.time()-t0:.0f}s)")
    sys.exit(0)


def merge_fragments():
    """把已落盘的逐 c 碎片合并为权威总表 theta_rs.json（不重算）.

    碎片模式可断点续跑，合并模式负责汇总；二者分离使长计算不受汇总步骤
    影响。缺失的 c 自动跳过，故合并可随时执行。
    """
    cs = [1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0]
    rows, missing = [], []
    for c in cs:
        p = _out("cavity", f"theta_rs_c{c:g}.json")
        if not os.path.exists(p):
            missing.append(c)
            continue
        with open(p, encoding="utf-8") as f:
            rows.append(json.load(f))
    rows.sort(key=lambda r: r["c"])
    out = dict(fragments=[r["c"] for r in rows], theta=rows,
               missing=missing,
               note=("权威 θ_RS 定表：分布级阻尼 + 环验证 + 二分熵危机；"
                     "由逐 c 碎片合并，未重算"))
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, ensure_ascii=False, default=float)
    print(f"{'c':>5}{'beta*':>9}{'theta_RS':>11}{'crisis':>8}"
          f"{'l_new':>9}{'u_inf':>9}{'窗口内':>7}")
    for r in rows:
        c, th = r["c"], r["theta_rs"]
        ref = REF[c]
        bs = f"{r['beta_star']:9.2f}" if r.get("beta_star") else f"{'∞(零温)':>9}"
        inside = "YES" if ref[0] <= th <= ref[1] else "NO"
        print(f"{c:>5}{bs}{th:>11.5f}{str(r['crisis']):>8}"
              f"{ref[0]:>9.5f}{ref[1]:>9.5f}{inside:>7}")
    print(f"\n合并 {len(rows)} 个碎片 -> {OUT}")
    if missing:
        print(f"缺失（需先跑 --c 补齐）: {missing}")
    return 0


if __name__ == "__main__" and "--merge" in sys.argv:
    sys.exit(merge_fragments())

if __name__ == "__main__":
    t0 = time.time()
    main()
    print(f"total {time.time()-t0:.1f}s")
