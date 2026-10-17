# -*- coding: utf-8 -*-
"""R804: min-sum 消息引导 CoreHD（conj:algogap 判决性实验）.

背景：u_∞−θ_RS = 0.006（c=3）被判定为"非度信息"（R448/R453）；八族局部/半局部
度基规则全部关闭（R750-R784）。本脚本检验**BP/min-sum 消息信息**能否压低
CoreHD 的删除数——conj:algogap 的可证伪条款显式点名 BP-guided 方法：
  任何局部多项式算法达到 < u_∞ − δ 即否证猜想。

分数 = f̂_v = min(1, M_v, M_v−m*_v)（向量化 loopy min-sum 的顶点局部成本，
即伪森林模型的分数过载指示器；R442 的"分数顶点"载体）。

变体：
  S0 = 纯 CoreHD（度基基线）
  S1 = 静态 W 引导（初始核上 min-sum 一次，W 冻结；平局按度）
  S3 = 动态 W 引导（每批 B 删后重跑 min-sum）

证书：删除集使核清空（构造性）；删除集的补集（核内）经独立并查集验证无圈；
删除密度须 ≥ ℓ(3)/n₂（核归一严格下界），违者即 bug（D-47 纪律）。

用法: python research/finiten/ms_guided_corehd.py [c] [n] [seeds] [batch_frac]
"""
import heapq
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.paths import out as out_path  # noqa: E402
from decycling.graphthy.graphs import sample_er_edges  # noqa: E402
from research.finiten.loopy_vectorized import (LoopyStructure,  # noqa: E402
                                               loopy_vec)


def build_adj(n, eu, ev):
    adj = [[] for _ in range(n)]
    for a, b in zip(eu.tolist(), ev.tolist()):
        adj[a].append(b)
        adj[b].append(a)
    return adj


def two_core(n, eu, ev):
    """剥叶到 2-核；返回 (core 顶点数组, core 边数组)。"""
    adj = build_adj(n, eu, ev)
    deg = np.array([len(a) for a in adj], dtype=np.int64)
    alive = np.ones(n, dtype=bool)
    st = [i for i in range(n) if deg[i] <= 1]
    while st:
        v = st.pop()
        if not alive[v]:
            continue
        alive[v] = False
        for w in adj[v]:
            if alive[w]:
                deg[w] -= 1
                if deg[w] <= 1:
                    st.append(w)
    cv = np.nonzero(alive)[0]
    remap = -np.ones(n, dtype=np.int64)
    remap[cv] = np.arange(len(cv))
    mask = alive[eu] & alive[ev]
    ce = np.stack([remap[eu[mask]], remap[ev[mask]]])
    return cv, ce


def minsum_scores(n_core, ce, seed, damp=0.5, iters=6000, tol=1e-10):
    """核上向量化 loopy min-sum；返回 (W_v, theta_B, converged, iters)。"""
    adj = [[] for _ in range(n_core)]
    eu, ev = ce[0], ce[1]
    for a, b in zip(eu.tolist(), ev.tolist()):
        adj[a].append(b)
        adj[b].append(a)
    st = LoopyStructure(adj)
    E, diff, niter, gam, rho = loopy_vec(st, seed=seed, damp=damp,
                                         iters=iters, tol=tol)
    mv = np.minimum(gam[st.v_flat], rho[st.v_flat])
    cs = np.concatenate(([0.0], np.cumsum(mv)))
    Mv = cs[st.v_start[1:]] - cs[st.v_start[:-1]]
    maskv = gam[st.v_flat] > 0.0
    mm = np.where(maskv, mv, -np.inf)
    owner = np.repeat(np.arange(n_core), np.diff(st.v_start))
    mstarv = np.full(n_core, -np.inf)
    np.maximum.at(mstarv, owner, mm)
    mstarv = np.where(np.isfinite(mstarv), mstarv, 0.0)
    Wv = np.minimum(1.0, np.minimum(Mv, Mv - mstarv))
    return Wv, E, bool(diff < tol), niter


def corehd_guided(n_core, ce, W=None, batch_recompute=0, seed=0, damp=0.5):
    """W 引导 CoreHD。返回 (isdel 布尔数组, 删除数, 消息日志)。"""
    eu, ev = ce[0], ce[1]
    adj = build_adj(n_core, eu, ev)
    deg = np.array([len(a) for a in adj], dtype=np.int64)
    alive = np.ones(n_core, dtype=bool)     # "仍在核内"（非"被保留"，D-47）
    isdel = np.zeros(n_core, dtype=bool)
    scores = np.zeros(n_core)
    if W is not None:
        scores[:] = W
    log = []
    pending = int(alive.sum())
    deleted_total = 0
    while pending > 0:
        if W is not None and batch_recompute and deleted_total > 0 \
                and deleted_total % batch_recompute == 0:
            idx = np.nonzero(alive)[0]
            if len(idx) > 2:
                remap = -np.ones(n_core, dtype=np.int64)
                remap[idx] = np.arange(len(idx))
                m = alive[eu] & alive[ev]
                sub = np.stack([remap[eu[m]], remap[ev[m]]])
                try:
                    Wv, E, conv, ni = minsum_scores(len(idx), sub, seed,
                                                    damp=damp)
                    scores[idx] = Wv
                    log.append({"core": len(idx), "thetaB": E,
                                "conv": conv})
                except Exception as e:  # noqa: BLE001
                    log.append({"core": len(idx), "err": str(e)[:80]})
                    scores[idx] = 0.0
        heap = [(-float(scores[i]), -int(deg[i]), int(i))
                for i in range(n_core) if alive[i]]
        heapq.heapify(heap)
        target = batch_recompute if (W is not None and batch_recompute) \
            else 10 ** 18
        deleted_this = 0
        while heap and pending > 0 and deleted_this < target:
            s, d, v = heapq.heappop(heap)
            if not alive[v]:
                continue
            if s != -float(scores[v]) or d != -int(deg[v]):  # D-47 回推
                heapq.heappush(heap, (-float(scores[v]), -int(deg[v]), v))
                continue
            alive[v] = False
            isdel[v] = True
            pending -= 1
            deleted_this += 1
            newly = []
            for w in adj[v]:
                if alive[w]:
                    deg[w] -= 1
                    if deg[w] <= 1:
                        newly.append(w)
            stk = list(newly)                    # 剥叶级联（免费保留）
            while stk:
                u = stk.pop()
                if not alive[u] or deg[u] > 1:
                    continue
                alive[u] = False
                pending -= 1
                for x in adj[u]:
                    if alive[x]:
                        deg[x] -= 1
                        if deg[x] <= 1:
                            stk.append(x)
        if deleted_this == 0 and pending > 0:
            raise RuntimeError("stall: heap empty but core nonempty")
        deleted_total += deleted_this
    return isdel, int(isdel.sum()), log


def verify_forest_core(n_core, ce, kept):
    parent = list(range(n_core))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    eu, ev = ce[0], ce[1]
    E = 0
    for a, b in zip(eu.tolist(), ev.tolist()):
        if kept[a] and kept[b]:
            E += 1
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[ra] = rb
    roots = len({find(i) for i in range(n_core) if kept[i]})
    kc = int(kept.sum())
    return E <= kc - roots, E, roots, kc


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    bfrac = float(sys.argv[4]) if len(sys.argv) > 4 else 0.02
    rho = 1.0
    for _ in range(200):
        rho = 1.0 - math.exp(-c * rho)
    lam = c * rho
    n2 = 1 - math.exp(-lam) * (1 + lam)
    res = {"c": c, "n": n, "n2": n2,
           "ell_core_norm": 0.12416 / n2,
           "theta_core_norm": 0.13479925127958434 / n2,
           "runs": []}
    print(f"refs (core-norm): ℓ'={res['ell_core_norm']:.5f} "
          f"θ'={res['theta_core_norm']:.5f}")
    for s in range(seeds):
        t0 = time.time()
        rng = np.random.default_rng(7000 + s)
        eu, ev = sample_er_edges(n, c, rng)
        cv, ce = two_core(n, eu, ev)
        nc = len(cv)
        W, E0, conv0, ni0 = minsum_scores(nc, ce, seed=s, damp=0.5)
        row = {"seed": s, "n_core": nc, "thetaB_core": E0 / nc,
               "ms_conv": conv0, "ms_iters": ni0}
        # S0 纯 CoreHD
        isd0, k0, _ = corehd_guided(nc, ce, W=None)
        ok0, *_ = verify_forest_core(nc, ce, ~isd0)
        row["corehd"] = k0 / nc
        row["corehd_ok"] = bool(ok0)
        # S1 静态 W
        isd1, k1, _ = corehd_guided(nc, ce, W=W.copy(), batch_recompute=0)
        ok1, *_ = verify_forest_core(nc, ce, ~isd1)
        row["staticW"] = k1 / nc
        row["static_ok"] = bool(ok1)
        # S3 动态 W
        isd3, k3, log3 = corehd_guided(nc, ce, W=W.copy(),
                                       batch_recompute=max(1, int(nc * bfrac)))
        ok3, *_ = verify_forest_core(nc, ce, ~isd3)
        row["dynW"] = k3 / nc
        row["dyn_ok"] = bool(ok3)
        row["dyn_thetaB_last"] = log3[-1].get("thetaB") if log3 else None
        row["secs"] = round(time.time() - t0, 1)
        assert ok0 and ok1 and ok3, (s, ok0, ok1, ok3)
        assert min(k0, k1, k3) / nc >= res["ell_core_norm"], "下界相容性失败"
        res["runs"].append(row)
        print(f"s={s} nc={nc} θ_B/nc={row['thetaB_core']:.5f} conv={conv0} | "
              f"CoreHD={row['corehd']:.5f} staticW={row['staticW']:.5f} "
              f"dynW={row['dynW']:.5f} ({row['secs']}s)", flush=True)
    p = out_path("finiten", "ms_guided_corehd.json")
    Path(p).write_text(json.dumps(res, indent=1, ensure_ascii=False,
                                  default=float), encoding="utf-8")
    print("->", p)


if __name__ == "__main__":
    main()
