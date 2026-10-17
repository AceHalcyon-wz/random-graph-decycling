# -*- coding: utf-8 -*-
"""第十六轮 · R16-B: RS 支重建（修正第 8/9 轮阻尼 bug 后的权威口径）。

## 失效模式（R16-A 确证）
第 8/9 轮种群动力学脚本的"阻尼"是**逐指标线性混合**
    q_i ← (1-d)·f(随机抽取的旧粒子) + d·q_i^{old}
两个加项是**独立**随机变量，故种群方差每轮乘以 ((1-d)^2 + d^2) = 0.5
(d=0.5)，数百轮后种群塌缩为点质量 —— 点质量是任何映射的平庸不动点,
它把能量压低 (c=3: β=8 处 0.115 对正确值 0.145; c=10 处 -0.024 对论文
锚点 0.483), 并制造出虚假的"熵危机"(s 过零) 与虚假的"稳定"(塌缩后的
点质量在双副本判据下必然稳定 => 第 9 轮 β_d > 14 亦受污染)。

正确的分布级阻尼: 每轮**保留** d·N 个旧粒子原值, 其余由当前种群重新
生成 —— 分布演化 P ← (1-d)T[P] + dP, 对特征模乘数 (1-d)μ+d。

## 本脚本做的事
1. **bug 复现**: 同一 (c,β) 下逐指标混合 vs 分布级阻尼, 记录种群标准差
   的逐轮衰减与最终能量差。
2. **RS 支重建**: c ∈ {1.5,2,3,4,6,8,10} × β ∈ {1,...,24}, 自适应阻尼 +
   周期-2 环探测, 输出 (e, s, 种群spread, 环指标)。
3. **实例 BP 交叉验证**: 真图 n=8000 上 β ∈ {4,8,16}, 与种群动力学对照
   (d=3 校准点上二者逐位一致, 见 R16-A)。
4. **零温极限**: min-sum (y=0) 多种子 + β→∞ 外推, 二者互校。

用法: python research/statphys/rs_branch.py [--c 3 8] [--quick]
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
from decycling import graphs as GR          # noqa: E402

OUT = _out("cavity", "rs_branch.json")


# ---------------------------------------------------------------------------
# (0) 两种阻尼的对照
# ---------------------------------------------------------------------------

def popdyn_indexwise(model, beta, N=65536, relax=200, meas=40, seed=0,
                     damp=0.5, init=None):
    """复现第 8/9 轮的逐指标混合阻尼 (damp = 旧值权重). 记录 spread 衰减."""
    rng = np.random.default_rng(seed)
    cfg = CV._model_cfg(model)
    if init is None:
        q0 = rng.uniform(0.2, 0.8, N)
        qR = rng.uniform(0.0, 0.5, N) * (1.0 - q0)
    else:
        q0, qR = init[0].copy(), init[1].copy()
    tr = []
    for _ in range(relax):
        k = cfg["kfun"](N, rng).astype(np.int64)
        flat, starts = CV._draw_inputs(rng, N, k)
        n0, nR = CV.bp_update(flat, k, starts, q0, qR, N, beta)
        q0 = (1.0 - damp) * n0 + damp * q0
        qR = (1.0 - damp) * nR + damp * qR
        tr.append(float(q0.std()))
    M = 65536
    ev = 0.0
    for _ in range(meas):
        k = cfg["kfun"](N, rng).astype(np.int64)
        flat, starts = CV._draw_inputs(rng, N, k)
        n0, nR = CV.bp_update(flat, k, starts, q0, qR, N, beta)
        q0 = (1.0 - damp) * n0 + damp * q0
        qR = (1.0 - damp) * nR + damp * qR
        dv = cfg["dfun"](M, rng).astype(np.int64)
        flat, starts = CV._draw_inputs(rng, N, dv)
        w0, wR, wX = CV._bp_terms(flat, dv, starts, q0, qR, M, beta)
        ev += float((w0 / np.maximum(w0 + wR + wX, 1e-300)).mean())
    return dict(e=ev / meas, spread=float(q0.std()),
                spread_first=float(tr[0]) if tr else 0.0,
                spread_mid=float(tr[len(tr) // 2]) if tr else 0.0)


def popdyn_correct(model, beta, N=65536, relax=400, meas=60, seed=0,
                   dkeep=0.0, init=None, trace=16):
    """分布级阻尼 (dkeep = 保留旧粒子的比例). 见 rs_audit.py 同名函数."""
    rng = np.random.default_rng(seed)
    cfg = CV._model_cfg(model)
    if init is None:
        q0 = rng.uniform(0.2, 0.8, N)
        qR = rng.uniform(0.0, 0.5, N) * (1.0 - q0)
    else:
        q0, qR = init[0].copy(), init[1].copy()

    def sweep(d):
        nonlocal q0, qR
        k = cfg["kfun"](N, rng).astype(np.int64)
        flat, starts = CV._draw_inputs(rng, N, k)
        n0, nR = CV.bp_update(flat, k, starts, q0, qR, N, beta)
        if d > 0.0:
            keep = rng.random(N) < d
            n0 = np.where(keep, q0, n0)
            nR = np.where(keep, qR, nR)
        q0, qR = n0, nR

    for _ in range(relax):
        sweep(dkeep)
    M = 65536
    phi_v = phi_e = e_v = 0.0
    tr = []
    for _ in range(meas):
        sweep(dkeep)
        dv = cfg["dfun"](M, rng).astype(np.int64)
        flat, starts = CV._draw_inputs(rng, N, dv)
        w0, wR, wX = CV._bp_terms(flat, dv, starts, q0, qR, M, beta)
        z = np.maximum(w0 + wR + wX, 1e-300)
        phi_v += float(np.log(z).mean())
        ev = float((w0 / z).mean())
        e_v += ev
        tr.append(ev)
        i1 = rng.integers(0, N, M)
        i2 = rng.integers(0, N, M)
        phi_e += float(CV.bp_edge_measure(q0[i1], qR[i1], q0[i2],
                                          qR[i2]).mean())
    phi = phi_v / meas - cfg["edgefac"] * phi_e / meas
    e = e_v / meas
    t = np.asarray(tr, dtype=float)
    d = np.diff(t)
    ring = dict(amp=0.5 * float(np.abs(d).mean()) if d.size else 0.0,
                alternation=float(np.mean(np.sign(d[:-1]) * np.sign(d[1:])
                                          < 0)) if d.size > 1 else 0.0)
    return dict(e=e, s=phi + beta * e, phi=phi, spread=float(q0.std()),
                ring=ring, dkeep=dkeep, N=N, beta=beta)


# ---------------------------------------------------------------------------
# (1) 单点作业 (供进程池)
# ---------------------------------------------------------------------------

def job_branch(args):
    c, beta, N, seed = args
    row = dict(c=c, beta=beta)
    r0 = popdyn_correct(("er", c), beta, N=N, relax=400, meas=60, seed=seed,
                        dkeep=0.0)
    row["e"] = r0["e"]
    row["s"] = r0["s"]
    row["spread"] = r0["spread"]
    row["ring_amp"] = r0["ring"]["amp"]
    row["ring_alt"] = r0["ring"]["alternation"]
    # 环显著时自动加分布级阻尼复算
    if r0["ring"]["alternation"] > 0.6 and r0["ring"]["amp"] > 1e-3:
        r1 = popdyn_correct(("er", c), beta, N=N, relax=500, meas=60,
                            seed=seed, dkeep=0.5)
        row["e"] = r1["e"]
        row["s"] = r1["s"]
        row["spread"] = r1["spread"]
        row["damped"] = True
    else:
        row["damped"] = False
    return row


def job_minsum(args):
    c, N, seed = args
    r = CV.popdyn(("er", c), y=0.0, N=N, relax=800, meas=80, seed=seed)
    return dict(c=c, seed=seed, e=r["e"], mean_gamma=r["mean_gamma"])


def job_instance(args):
    c, beta, n, seed = args
    rng = np.random.default_rng(1234 + seed)
    u, v = GR.sample_er_edges(n, c, rng=rng)
    g = CV.instance_bp_build(n, u, v)
    best = None
    for dp in (0.3, 0.15, 0.08):
        q0, qR, it, diff, conv = CV.instance_bp_run(g, beta, iters=4000,
                                                    tol=1e-11, damp=dp,
                                                    seed=seed)
        m = CV.instance_bp_measure(g, q0, qR, beta, c / 2.0)
        best = dict(c=c, beta=beta, seed=seed, damp=dp, iters=int(it),
                    diff=float(diff), converged=bool(conv),
                    e=float(m["e"]), s=float(m["s"]))
        if conv:
            break
    return best


# ---------------------------------------------------------------------------
# 主程序
# ---------------------------------------------------------------------------

REF = {1.5: (0.01142, 0.01350, 0.0139, 0.013360),
       2.0: (0.04368, 0.05079, 0.0520, 0.049257),
       3.0: (0.12994, 0.14072, 0.1408, 0.134924),
       4.0: (0.20620, 0.22220, 0.2210, 0.213544),
       6.0: (0.31504, 0.34731, 0.3429, 0.273587),
       8.0: (0.39835, 0.43597, 0.4286, 0.209644),
       10.0: (0.46162, 0.50184, 0.5000, None)}


def main():
    quick = "--quick" in sys.argv
    cs = [3.0, 6.0, 8.0, 10.0] if quick else [1.5, 2.0, 3.0, 4.0, 6.0, 8.0,
                                              10.0]
    if "--c" in sys.argv:
        i = sys.argv.index("--c")
        cs = [float(x) for x in sys.argv[i + 1:]]
    betas = [1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0, 24.0]
    N = 65536
    n_inst = 8000
    res = {"N": N, "betas": betas, "cs": cs}

    # ---- (0) bug 复现 ----
    print("=" * 78)
    print("(0) 阻尼 bug 复现  (c=3, beta=8, N=65536, 200 轮 relax)")
    bug = {}
    for c, b in ((3.0, 8.0), (10.0, 8.0)):
        a = popdyn_indexwise(("er", c), b, N=N, relax=200, meas=40, seed=3,
                             damp=0.5)
        d0 = popdyn_correct(("er", c), b, N=N, relax=400, meas=60, seed=3,
                            dkeep=0.0)
        d5 = popdyn_correct(("er", c), b, N=N, relax=500, meas=60, seed=3,
                            dkeep=0.5)
        bug[f"c{c}"] = dict(indexwise=a, correct=d0["e"], damped=d5["e"],
                            correct_spread=d0["spread"],
                            damped_spread=d5["spread"])
        print(f"  c={c}: 逐指标混合 e={a['e']:.5f} (spread "
              f"{a['spread_first']:.4f}->{a['spread']:.2e}) | "
              f"无阻尼 e={d0['e']:.5f} (spread {d0['spread']:.4f}) | "
              f"分布级阻尼0.5 e={d5['e']:.5f} (spread {d5['spread']:.4f})")
    res["bug"] = bug

    # ---- (1) RS 支重建 (并行) ----
    print("=" * 78)
    print("(1) RS 支重建 (分布级自适应阻尼 + 环探测)")
    jobs = [(c, b, N, 11) for c in cs for b in betas]
    with ProcessPoolExecutor(max_workers=8) as ex:
        rows = list(ex.map(job_branch, jobs))
    res["branch"] = rows
    print(f"{'c':>5}{'beta':>6}{'e':>10}{'s':>10}{'spread':>9}"
          f"{'环amp':>9}{'环alt':>7}{'阻尼':>6}")
    for r in rows:
        print(f"{r['c']:>5}{r['beta']:>6.0f}{r['e']:>10.5f}{r['s']:>10.5f}"
              f"{r['spread']:>9.4f}{r['ring_amp']:>9.5f}"
              f"{r['ring_alt']:>7.2f}{str(r['damped']):>6}")

    # ---- (2) 实例 BP 交叉验证 ----
    print("=" * 78)
    print(f"(2) 实例 BP 交叉验证 (n={n_inst})")
    jobs = [(c, b, n_inst, 0) for c in cs for b in (4.0, 8.0, 16.0)]
    with ProcessPoolExecutor(max_workers=8) as ex:
        inst = list(ex.map(job_instance, jobs))
    res["instance"] = inst
    print(f"{'c':>5}{'beta':>6}{'e':>10}{'s':>10}{'conv':>7}{'iters':>7}"
          f"{'damp':>7}")
    for r in inst:
        print(f"{r['c']:>5}{r['beta']:>6.0f}{r['e']:>10.5f}{r['s']:>10.5f}"
              f"{str(r['converged']):>7}{r['iters']:>7}{r['damp']:>7.2f}")

    # ---- (3) 零温 min-sum ----
    print("=" * 78)
    print("(3) 零温 min-sum (y=0), 3 种子")
    jobs = [(c, N, s) for c in cs for s in (0, 1, 2)]
    with ProcessPoolExecutor(max_workers=8) as ex:
        ms = list(ex.map(job_minsum, jobs))
    res["minsum"] = ms
    agg = {}
    for r in ms:
        agg.setdefault(r["c"], []).append(r["e"])
    print(f"{'c':>5}{'min-sum e':>12}{'spread':>10}"
          f"{'l_new':>9}{'u_inf':>9}{'SA':>9}{'旧min-sum':>11}")
    for c in cs:
        v = agg[c]
        ref = REF.get(c, (float('nan'),) * 4)
        print(f"{c:>5}{np.mean(v):>12.5f}{max(v)-min(v):>10.2e}"
              f"{ref[0]:>9.5f}{ref[1]:>9.5f}{ref[2]:>9.5f}"
              f"{(ref[3] if ref[3] else float('nan')):>11.5f}")

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, ensure_ascii=False, default=float)
    print(f"\n-> {OUT}")


if __name__ == "__main__":
    t0 = time.time()
    main()
    print(f"total {time.time()-t0:.1f}s")
