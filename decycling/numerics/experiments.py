# -*- coding: utf-8 -*-
"""
有限 n 实验 (全部输出为数值结果 + 强制独立验证的证书).

  sa_pipeline              主数值管线: 解析常数表 + n=1e6 的 2-核经验
                           对照 + SA 基态证书 -> results.json / summary.png
  upper_bound_experiment   定理 D/D* 的证伪检验: (A) 判据检验 (按解析
                           (J*, theta*) 删除后残余 2-核应为 O(1));
                           (B) 迭代算法产出的无圈证书
                           -> verify_upper_bound.json
  scaling_study            迭代算法的有限尺寸标度 (对照 u*(c))
                           -> scaling_multiround.json
  nopeel_experiment        无中间剥叶变体的有限 n 实现
                           -> verify_nopeel.json

证书一律经独立并查集无圈性验证 (graphs.is_forest), 不使用算法自身的簿记.
"""
import json
import os
import time

import numpy as np

from ..graphthy import graphs as gr
from ..graphthy import mathcore as mc
from ..statphys import sa as sa_mod
from ..paths import out as _out

ANALYTIC_CS = [1.25, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 7.0, 8.0]
SA_FULL_POINTS = ([("ER", 1.5), ("ER", 2.0), ("ER", 3.0), ("ER", 4.0),
                   ("ER", 6.0), ("ER", 8.0), ("ER", 10.0),
                   ("REG", 3), ("REG", 4), ("REG", 6)])
SA_QUICK_POINTS = [("REG", 3), ("ER", 3.0)]

#: 产物名 -> 流水线环节（集中登记，避免各调用点重复拼路径）
WHERE = {
    "results.json": "groundstate",
    "verify_upper_bound.json": "finiten",
    "scaling_multiround.json": "finiten",
    "verify_nopeel.json": "finiten",
}


def _dump(name, obj):
    path = _out(WHERE.get(name, "analytic"), name)
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=1)
    return path


# ----------------------------------------------------------------------------
# 主数值管线 (decycling_main)
# ----------------------------------------------------------------------------

def analytic_rows(cs=None):
    """解析常数表. upper 列用恒等式 r(c) = (c-2)/2 + q(c) (分量-超额会计)."""
    cs = ANALYTIC_CS if cs is None else cs
    rows = []
    for c in cs:
        ac = mc.analytic_core(c)
        rows.append(dict(c=c, **ac,
                         psi=mc.psi_const(c),
                         fm=1 - mc.alpha_star(c),
                         upper=(c - 2) / 2 + mc.q_comp(c)))
    return rows


def run_sa_point(model, param, n, seed, sweeps):
    """一个 (模型, 参数, 种子) 上的贪心初值 + SA 基态证书."""
    rng = np.random.default_rng(seed * 7919 + int(1000 * param)
                                + (0 if model == "ER" else 555))
    t0 = time.time()
    if model == "ER":
        ei, ej = gr.sample_er_edges(n, param, rng)
    else:
        ei, ej = gr.sample_regular_edges(n, int(param), rng)
    alive, ae, n_core, m_core, deg_core = gr.two_core_np(n, ei, ej)
    sb = gr.sorted_excess_bound(deg_core, n_core, m_core, n)
    vids = np.where(alive)[0]
    pos = np.full(n, -1, dtype=np.int32)
    pos[vids] = np.arange(n_core, dtype=np.int32)
    adj = gr.build_adj(n_core, pos[ei[ae]], pos[ej[ae]])
    S0 = sa_mod.greedy_fvs(adj, n_core)
    assert sa_mod.verify_fvs(adj, n_core, S0), "greedy S0 is not a valid FVS"
    t1 = time.time()
    Sbest = sa_mod.sa_fvs(adj, n_core, S0, seed, sweeps=sweeps)
    t2 = time.time()
    assert sa_mod.verify_fvs(adj, n_core, Sbest), "SA best_S is not a valid FVS"
    assert len(Sbest) <= len(S0), "SA worse than greedy init"
    return dict(model=model, param=float(param), n=n, seed=seed,
                n_core=n_core, m_core=m_core, r_core=m_core - n_core,
                sorted_bound=sb,
                greedy=len(S0) / n, sa=len(Sbest) / n,
                t_pre=t1 - t0, t_sa=t2 - t1)


def sa_pipeline(full=False, verbose=True):
    """主数值管线. 返回 results 字典 (同时写入 results.json 与 summary.png)."""
    results = {"sa": [], "core_emp": [], "analytic": []}

    if verbose:
        print("== analytic constants ==")
        print(f"{'c':>6} {'rho':>8} {'n2/n':>8} {'m2/n':>8} {'r/n':>8} "
              f"{'Psi(c)':>8} {'1-a*':>8} {'U(c)':>8}")
    for row in analytic_rows():
        results["analytic"].append(row)
        if verbose:
            print(f"{row['c']:>6.2f} {row['rho']:>8.4f} {row['n2']:>8.4f} "
                  f"{row['m2']:>8.4f} {row['r']:>8.4f} {row['psi']:>8.4f} "
                  f"{row['fm']:>8.4f} {row['upper']:>8.4f}")

    if verbose:
        print("\n== empirical core (n=1e6) vs analytic ==")
    n_big = 1_000_000
    for c in ([2.0, 3.0, 4.0, 6.0, 8.0] if full else [3.0]):
        rng = np.random.default_rng(12345)
        ei, ej = gr.sample_er_edges(n_big, c, rng)
        alive, ae, n_core, m_core, deg_core = gr.two_core_np(n_big, ei, ej)
        sb = gr.sorted_excess_bound(deg_core, n_core, m_core, n_big)
        ac = mc.analytic_core(c)
        results["core_emp"].append(dict(
            c=c, n=n_big, n2_emp=n_core / n_big, n2_ana=ac["n2"],
            m2_emp=m_core / n_big, m2_ana=ac["m2"],
            r_emp=(m_core - n_core) / n_big, r_ana=ac["r"],
            sb_emp=sb, sb_ana=mc.psi_const(c)))
        if verbose:
            print(f"c={c:>.1f}: n2 {n_core / n_big:.4f} vs {ac['n2']:.4f} | "
                  f"m2 {m_core / n_big:.4f} vs {ac['m2']:.4f} | "
                  f"r {(m_core - n_core) / n_big:.4f} vs {ac['r']:.4f} | "
                  f"Psi {sb:.4f} vs {mc.psi_const(c):.4f}")

    n_sa = 50000 if full else 8000
    sweeps = 300 if full else 80
    pts = SA_FULL_POINTS if full else SA_QUICK_POINTS
    seeds = (1, 2) if full else (1,)
    if verbose:
        print(f"\n== SA ground states (n={n_sa}, sweeps={sweeps}) ==")
    for model, param in pts:
        for seed in seeds:
            t0 = time.time()
            res = run_sa_point(model, param, n_sa, seed, sweeps)
            results["sa"].append(res)
            if verbose:
                print(f"{model} param={param}: seed{seed} "
                      f"ncore={res['n_core']} sorted={res['sorted_bound']:.4f} "
                      f"greedy={res['greedy']:.4f} SA={res['sa']:.4f} "
                      f"({time.time() - t0:.0f}s)", flush=True)

    path = _dump("results.json", results)
    if verbose:
        print("\nsaved:", path)
    try:
        from .plots import summary_figure
        p = summary_figure(results)
        if verbose:
            print("saved:", p)
    except Exception as e:                                  # 图形失败不影响数值
        print("plot skipped:", e)
    return results


# ----------------------------------------------------------------------------
# 定理 D / D* 的证伪检验
# ----------------------------------------------------------------------------

def upper_bound_experiment(c, n, seed, verbose=True):
    """(A) 按解析 (J*, theta*) 单次删除后残余 2-核应为 O(1);
    (B) 迭代算法给出经独立验证的无圈证书."""
    from ..graphthy.mathcore import KMAX
    rng = np.random.default_rng(seed)
    u, v = gr.gen_er(n, c, rng)
    start, nbr = gr.build_csr(n, u, v)
    res = {"c": c, "n": n, "seed": seed, "m": len(u)}

    # ---- (A) one-shot on G-degrees ------------------------------------
    p = mc.pois(c, KMAX)
    D = float(np.dot(np.arange(KMAX + 1, dtype=float), p))
    cost_pred, J, th = mc.one_shot(p, D, KMAX)

    gdeg = np.bincount(np.concatenate([u, v]), minlength=n)
    kill = np.zeros(n, dtype=bool)
    if J is not None:
        kill = gdeg > J
        eqJ = np.flatnonzero(gdeg == J)
        if th > 0 and len(eqJ):
            pick = rng.choice(eqJ, size=int(round(th * len(eqJ))), replace=False)
            kill[pick] = True
    deleted_A = int(kill.sum())
    core_mask, _ = gr.peel_core(start, nbr, ~kill)
    res["oneshot"] = {"J": int(J), "theta": float(th),
                      "deleted": deleted_A, "deleted_frac": deleted_A / n,
                      "pred_frac": cost_pred,
                      "surviving_core": int(core_mask.sum()),
                      "surviving_core_frac": int(core_mask.sum()) / n}

    # ---- (B) multi-round adaptive algorithm ----------------------------
    deleted_B, ok, steps, mask = gr.run_multiround_peel(u, v, n, start, nbr,
                                                        frac=False)
    _, ne, nv, comp = gr.is_forest(u, v, ~mask)
    res["multiround"] = {"deleted": deleted_B, "deleted_frac": deleted_B / n,
                         "certificate_valid": bool(ok),
                         "residual_edges": ne, "residual_vertices": nv,
                         "residual_components": comp,
                         # frac=False 时 theta 恒为 1, 保留 (J, 删除数) 二元组
                         # 以与既有结果文件的 schema 一致
                         "steps": [s[:2] for s in steps[:40]]}
    if verbose:
        o = res["oneshot"]
        print(f"  c={c} n={n} seed={seed}")
        print(f"    (A) one-shot: J={o['J']}, theta={o['theta']:.3f}, "
              f"deleted={o['deleted_frac']:.4f} (pred {o['pred_frac']:.4f}), "
              f"surviving 2-core = {o['surviving_core']} vertices"
              f"  [frac {o['surviving_core_frac']:.2e}]")
        print(f"    (B) multi-round: deleted={res['multiround']['deleted_frac']:.4f}, "
              f"certificate valid={ok} (residual: {nv} v, {ne} e, {comp} comp)")
    return res


def upper_bound_sweep(cs=(1.5, 2.0, 3.0, 4.0, 6.0, 8.0), n=100000,
                      seeds=(1, 2), verbose=True):
    """对 (c, seed) 网格跑 upper_bound_experiment, 写入 verify_upper_bound.json."""
    out = [upper_bound_experiment(c, n, s, verbose) for c in cs for s in seeds]
    path = _dump("verify_upper_bound.json", out)
    if verbose:
        print("\nwritten ->", path)
    return out


# ----------------------------------------------------------------------------
# 有限尺寸标度
# ----------------------------------------------------------------------------

def scaling_study(ns=(30000, 120000, 480000), cs=(3.0, 8.0), verbose=True):
    """带分数末步的迭代算法随 n 的标度, 对照解析 u*(c)."""
    out = []
    if verbose:
        print(f"{'c':>4} {'n':>8} {'u_multi':>9} {'sim(frac)':>10} "
              f"{'sim(full)':>10} {'valid':>6} {'resid core':>11}")
    for c in cs:
        uM, JM, thM = mc.multi_round(c)
        for n in ns:
            rng = np.random.default_rng(12345 + n)
            u, v = gr.gen_er(n, c, rng)
            start, nbr = gr.build_csr(n, u, v)
            d_frac, ok1, st1, _ = gr.run_multiround_peel(u, v, n, start, nbr,
                                                         frac=True)
            d_full, ok2, st2, _ = gr.run_multiround_peel(u, v, n, start, nbr,
                                                         frac=False)
            resid = n - d_frac
            if verbose:
                print(f"{c:4.1f} {n:8d} {uM:9.4f} {d_frac / n:10.4f} "
                      f"{d_full / n:10.4f} {str(ok1):>6} {resid:11d}")
            out.append(dict(c=c, n=n, u_multi=uM, sim_frac=d_frac / n,
                            sim_full=d_full / n, valid=ok1,
                            lastJ=st1[-1][0] if st1 else None,
                            lasttheta=st1[-1][2] if st1 else None,
                            steps=st1))
    path = _dump("scaling_multiround.json", out)
    if verbose:
        print("\nwritten ->", path)
    return out


# ----------------------------------------------------------------------------
# 无中间剥叶变体
# ----------------------------------------------------------------------------

def nopeel_experiment(ns=(60000,), cs=(2.0, 3.0, 4.0, 8.0), verbose=True):
    """无剥叶迭代删除的有限 n 实现, 对照解析 u_2(c)."""
    out = []
    if verbose:
        print(f"{'c':>4} {'n':>8} {'u_2':>8} {'sim(frac)':>10} "
              f"{'sim(full)':>10} {'forest?':>8} {'resid.cyc':>10}")
    for c in cs:
        u2 = mc.multi_nopeel_frac(c)
        for n in ns:
            rng = np.random.default_rng(777 + n)
            u, v = gr.gen_er(n, c, rng)
            start, nbr = gr.build_csr(n, u, v)
            d1, ok1, st1, ex1, _ = gr.run_multiround_nopeel(
                u, v, n, start, nbr, use_frac=True,
                rng=np.random.default_rng(1))
            d2, ok2, st2, ex2, _ = gr.run_multiround_nopeel(
                u, v, n, start, nbr, use_frac=False)
            if verbose:
                print(f"{c:4.1f} {n:8d} {u2:8.4f} {d1 / n:10.4f} {d2 / n:10.4f} "
                      f"{str(ok1):>8} {ex1:10d}")
            out.append(dict(c=c, n=n, u2=u2, sim_frac=d1 / n, sim_full=d2 / n,
                            valid=ok1, resid_cycles=ex1,
                            steps=[(s[0], s[1]) for s in st1]))
    path = _dump("verify_nopeel.json", out)
    if verbose:
        print("\nwritten ->", path)
    return out
