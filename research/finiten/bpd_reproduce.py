# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 NUM-5（E-9 强制前置）：忠实复现 Zhou 2013 的 BPD，裁决 conj:algogap。

规格（源 = Zhou, EPJB 86:455 (2013) §3–§5 全文，2026-09-14 精读；见权威文档 R981）：
  · 模型 Z(x) = Σ exp[x Σ_i (1−δ_{A_i,0}) w_i] Π C_ij，w_i ≡ 1（文中数值部分），x = 重加权参数
    （x 越大越偏置"占据"= 保留 ⟹ 与本项目 cavity.py 的 β 同向：z_i = e^{-β} + e^{Tin}(1+Rin)）。
  · BPD：每轮 ① 跑 T 轮 BP；② 按**顶点空概率 q_i^0 最大**选 fN 个顶点并入 FVS 并删点删边；
         ③ 递归剥除度 ≤1 顶点（**不计入 FVS**）；④ 图非空则回到 ①。
  · 参数：ER x = 12、RR/晶格 x = 7；f = 0.01；N = 1e5、96 实例；报告 = BPD 达 RS 预测。

本脚本在 ER c=3 上跑 BPD，输出 u_BPD = |FVS|/n，与 θ_RS(3) = 0.13480 及
本项目 dynW 的 0.1375 对照（R981 已预注册三分支）。**证书独立验证**（并查集，不复用算法簿记）。
口径偏差（须记录）：Zhou 用**随机序逐点顺序更新**；本项目 `instance_bp_run` 为**并行更新 + 阻尼**（D-16 级偏差，写进 JSON）。
用法: python research/finiten/bpd_reproduce.py [n] [c] [x] [f] [T] [seeds] [tag]
输出：decycling_results/finiten/bpd_reproduce_<tag>.json
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling.paths import out  # noqa: E402
from decycling.graphthy.graphs import sample_er_edges  # noqa: E402
from decycling.statphys.cavity import instance_bp_build, instance_bp_run  # noqa: E402


def vertex_q0(g, q0, qR, beta):
    """每个顶点的空概率 q_i^0 = w0/z_i（与 instance_bp_measure 的 z_i 同式，逐顶点返回）。"""
    n, src, dst, rev = g["n"], g["src"], g["dst"], g["rev"]
    w0 = float(np.exp(-beta))
    Q = np.maximum(q0 + qR, 1e-300)
    lnQ = np.log(Q)
    r = (1.0 - q0) / Q
    Tin = np.zeros(n)
    Rin = np.zeros(n)
    if len(src):
        np.add.at(Tin, dst, lnQ)
        np.add.at(Rin, dst, r)
    has = (g["start"][1:] > g["start"][:-1])
    zi = np.where(has, w0 + np.exp(Tin) * (1.0 + Rin), w0 + 1.0)
    zi = np.maximum(zi, 1e-300)
    return w0 / zi


def peel(edges_set, alive):
    """递归剥除度 ≤1 顶点；返回 (剩余顶点集, 剥除集)。"""
    deg = np.zeros(len(alive), dtype=np.int64)
    adj = [[] for _ in range(len(alive))]
    for (a, b) in edges_set:
        adj[a].append(b)
        adj[b].append(a)
    for v in range(len(alive)):
        deg[v] = len(adj[v]) if alive[v] else 0
    stack = [v for v in range(len(alive)) if alive[v] and deg[v] <= 1]
    peeled = []
    while stack:
        v = stack.pop()
        if not alive[v] or deg[v] > 1:
            continue
        alive[v] = False
        peeled.append(v)
        for w in adj[v]:
            if alive[w]:
                deg[w] -= 1
                if deg[w] <= 1:
                    stack.append(w)
    rem = [e for e in edges_set if alive[e[0]] and alive[e[1]]]
    return rem, peeled


def run_bpd(n, c, x, f, T, seed=0, max_rounds=400, damp=0.5, verbose=True):
    rng = np.random.default_rng(seed)
    u, v = sample_er_edges(n, c, rng)
    edges = [(int(a), int(b)) for a, b in zip(u.tolist(), v.tolist())]
    edges = list(dict.fromkeys([tuple(sorted(e)) for e in edges]))
    edges_all = list(edges)                      # 原图边集（证书验证用）
    alive = np.ones(n, dtype=bool)
    fvs = set()
    edges, peeled = peel(edges, alive)          # 初始剥叶
    hist = []
    t0 = time.time()
    for rnd in range(max_rounds):
        ncur = int(alive.sum())
        if not edges:
            break
        g = instance_bp_build(n, np.array([e[0] for e in edges], dtype=np.int64),
                              np.array([e[1] for e in edges], dtype=np.int64))
        q0, qR, iters, diff, conv = instance_bp_run(g, x, iters=T, tol=1e-9,
                                                    damp=damp, seed=seed + rnd)
        qv = vertex_q0(g, q0, qR, x)
        n_remove = max(1, int(round(f * ncur)))
        alive_idx = np.flatnonzero(alive)
        order = alive_idx[np.argsort(-qv[alive_idx], kind="stable")][:n_remove]
        for w in order.tolist():
            if alive[w]:
                fvs.add(int(w))
                alive[w] = False
        edges, _p = peel(edges, alive)
        if verbose and (rnd % 10 == 0 or not edges):
            print(json.dumps({"round": rnd, "ncur": ncur, "fvs": len(fvs),
                              "alive": int(alive.sum()), "conv": bool(conv),
                              "bp_iters": int(iters), "secs": round(time.time() - t0, 1)}),
                  flush=True)
        hist.append({"round": rnd, "ncur": ncur, "fvs": len(fvs), "converged": bool(conv)})
        if int(alive.sum()) <= 1:
            break

    # ---- 独立证书验证：G − FVS 必须是森林（并查集，不复用算法簿记；用本实例自己的原图边集）----
    keep = np.ones(n, dtype=bool)
    for w in fvs:
        keep[w] = False
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    acyclic = True
    for (a, b) in edges_all:
        if keep[a] and keep[b]:
            ra, rb = find(a), find(b)
            if ra == rb:
                acyclic = False
            else:
                parent[ra] = rb
    return {"n": n, "c": c, "x": x, "f": f, "T": T, "seed": seed,
            "u_BPD": len(fvs) / n, "fvs_size": len(fvs),
            "n_edges_orig": len(edges_all), "remaining_alive": int(alive.sum()),
            "certificate_forest": bool(acyclic),
            "rounds": len(hist), "history": hist[:50],
            "secs": round(time.time() - t0, 1)}


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
    c = float(sys.argv[2]) if len(sys.argv) > 2 else 3.0
    x = float(sys.argv[3]) if len(sys.argv) > 3 else 12.0
    f = float(sys.argv[4]) if len(sys.argv) > 4 else 0.01
    T = int(sys.argv[5]) if len(sys.argv) > 5 else 200
    seeds = int(sys.argv[6]) if len(sys.argv) > 6 else 2
    tag = sys.argv[7] if len(sys.argv) > 7 else f"n{n}_c{c}"
    rows = []
    for s in range(seeds):
        r = run_bpd(n, c, x, f, T, seed=s)
        rows.append(r)
        print(json.dumps({k: r[k] for k in ("n", "c", "x", "f", "T", "seed", "u_BPD",
                                            "fvs_size", "certificate_forest", "rounds",
                                            "secs")}, ensure_ascii=False), flush=True)
    rep = {"task": "NUM-5", "spec_source": "Zhou 2013 EPJB 86:455 §3-§5 (arXiv:1307.6948)",
           "theta_RS_c3": 0.13480, "dynW_reference": 0.1375, "u_inf_c3": 0.14072,
           "caveat": "并行更新+阻尼 (damp=0.5) 与 Zhou 的随机序逐点顺序更新不同（D-16 级口径偏差）",
           "rows": rows,
           "verdict_hint": ("u_BPD 接近 θ_RS ⟹ conj:algogap 的 u_dyn>θ_RS 形态需撤回"
                            if rows and abs(np.mean([r["u_BPD"] for r in rows]) - 0.13480) < 0.002
                            else "见逐行值，按 R981 三分支判读")}
    p_out = out("finiten", f"bpd_reproduce_{tag}.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1, default=str)
    print("->", p_out)


if __name__ == "__main__":
    main()
