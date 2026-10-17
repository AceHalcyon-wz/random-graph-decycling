# -*- coding: utf-8 -*-
"""第 7 轮 · min-sum 在**带环实例**上对暴力枚举的验证（R7-B）。

## 为什么做这个实验
第 4/6 轮的 min-sum 种群动力学在大 c 处给出 e_RS 远低于已证下界 ℓ(c)
（c=12 时 0.246 对 ℓ=0.462），且 e_RS(c) 在 c≈5.5 后**非单调下降**
（而 φ/n 在标准耦合下必随 c 单调增）。两种解释互斥：

  (a) 物理：RS 支在 c ≳ 5.5 处失稳（自旋玻璃转变），零温 RS 落到伪支；
  (b) 实现：min-sum 消息/能量公式有缺陷，在带环图上就错。

本实验是 (a)/(b) 的**判别实验**：已有验证 `validate_against_bruteforce` 只测了
**树**（树上无环，min-sum 精确是平凡结论，测不出带环项）。这里直接在小规模
ER 实例（有环）上跑 loopy min-sum，与暴力枚举的 E_0 逐例对照。

若在小实例上 min-sum ≈ E_0（逐例吻合或差 ≤1），则实现正确、(a) 成立；
若系统性偏离，则是 (b)。

## 实现要点
min-sum 消息在**有向半边**上：槽位 p=(i→j) 的输入是 {rev[q] : q ∈ seg(i), q ≠ p}，
其中 seg(i) = [start[i], start[i+1]) 是 i 的全部出槽，rev[p]=(j→i)。
- 段和减去自身即可排除：Σ_{q≠p} = S[src[p]] − val[rev[p]]。
- 段内"排除自身的最大值"需要 top-2：若被排除的恰是唯一最大元则取次大。
  实现上先算每段的 (top1, argcnt, top2)，再逐槽位判定（只对 γ>0 的输入计）。

用法: python research/statphys/instance_bp_minsum.py [nmax=10] [seeds=3]
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling import cavity as cv                 # noqa: E402
from decycling import graphs as gr                 # noqa: E402
from decycling.paths import out as _out            # noqa: E402


def build_instance(n, c, seed):
    """ER 简单图 → 邻接表 + 有向半边索引。"""
    rng = np.random.default_rng(seed)
    u, v = gr.gen_er(n, c, rng)
    adj = [[] for _ in range(n)]
    for a, b in zip(u, v):
        adj[a].append(b)
        adj[b].append(a)
    # 有向半边: (i, j) for i, j in adj[i]
    src, dst = [], []
    for i in range(n):
        for j in adj[i]:
            src.append(i)
            dst.append(j)
    src = np.array(src, dtype=np.int64)
    dst = np.array(dst, dtype=np.int64)
    key = src * n + dst
    key_r = dst * n + src
    order = np.argsort(key_r, kind="stable")
    rev = order[np.searchsorted(key_r[order], key)]
    return adj, src, dst, rev


def minsum_loopy(adj, src, dst, rev, iters=3000, damp=0.5, tol=1e-12,
                 seed=0):
    """图上迭代 min-sum。返回 (E_Bethe, 收敛信息)。"""
    n = len(adj)
    ne = len(src)
    rng = np.random.default_rng(seed)
    gam = rng.uniform(0.1, 1.0, ne)
    rho = rng.uniform(0.0, 1.5, ne)

    def update(gam, rho):
        m = np.minimum(gam, rho)
        mv = m[rev]                       # 槽位 q 处"来自对端的"m 值
        gv = gam[rev]
        g2 = np.empty(ne)
        r2 = np.empty(ne)
        for i in range(n):
            lo, hi = int(np.searchsorted(src, i)), int(np.searchsorted(src, i + 1))
            if lo >= hi:
                continue
            q = np.arange(lo, hi)
            mm, gg = mv[q], gv[q]
            S = mm.sum()
            cand = np.where(gg > 0.0, mm, -np.inf)
            # top-2 (带并列计数)
            order = np.argsort(-cand)
            top1 = cand[order[0]]
            cnt1 = int(np.count_nonzero(cand == top1))
            top2 = -np.inf
            if cnt1 == 1 and len(order) > 1:
                top2 = cand[order[1]]
            if not np.isfinite(top1):
                top1 = 0.0
            for t, p in enumerate(q):
                M = S - mm[t]
                if np.isfinite(cand[t]) and cand[t] == top1:
                    mstar = top2 if cnt1 == 1 else top1
                else:
                    mstar = top1
                if not np.isfinite(mstar) or mstar < 0.0:
                    mstar = 0.0
                W = min(1.0, M, M - mstar)
                W = max(W, 0.0)
                g2[p] = 1.0 - W
                r2[p] = M - W
        return g2, r2

    for it in range(iters):
        g2, r2 = update(gam, rho)
        g2 = damp * g2 + (1 - damp) * gam
        r2 = damp * r2 + (1 - damp) * rho
        diff = max(float(np.abs(g2 - gam).max()), float(np.abs(r2 - rho).max()))
        gam, rho = g2, r2
        if diff < tol:
            break

    # Bethe 能量 = Σ_i f̂_i − Σ_{(i,j)} f̂_ij
    m = np.minimum(gam, rho)
    E = 0.0
    for i in range(n):
        ins = [int(rev[p]) for p in range(len(src)) if src[p] == i]
        mm = m[ins]
        gg = gam[ins]
        M = float(mm.sum())
        cand = [mm[t] for t in range(len(ins)) if gg[t] > 0.0]
        mstar = max(cand) if cand else 0.0
        E += min(1.0, M, M - mstar)
    for i in range(n):
        for j in adj[i]:
            if i < j:
                p = int(np.searchsorted(src * n + dst, i * n + j))
                gi, ri = gam[p], rho[p]
                gj, rj = gam[rev[p]], rho[rev[p]]
                mi, mj = min(gi, ri), min(gj, rj)
                terms = [gi + gj]
                if gi > 0:
                    terms.append(mj)
                if gj > 0:
                    terms.append(mi)
                E -= min(terms)
    return float(E), dict(iters=it + 1, diff=diff)


def exact_phi(n, adj):
    """精确去环数 φ：枚举顶点子集，取使剩余为森林的最小大小。"""
    best = n
    for mask in range(1 << n):
        k = bin(mask).count("1")
        if k >= best:
            continue
        # 剩余子图是否无圈
        keep = [i for i in range(n) if not (mask >> i) & 1]
        idx = {v: t for t, v in enumerate(keep)}
        par = list(range(len(keep)))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        ok = True
        for v in keep:
            for w in adj[v]:
                if w in idx and idx[w] > idx[v]:
                    a, b = find(idx[v]), find(idx[w])
                    if a == b:
                        ok = False
                        break
                    par[a] = b
            if not ok:
                break
        if ok:
            best = k
    return best


def main():
    args = dict(a.split("=") for a in sys.argv[1:] if "=" in a)
    nmax = int(float(args.get("nmax", 10)))
    nseeds = int(float(args.get("seeds", 3)))
    cs = tuple(float(x) for x in args.get("cs", "2,3,4").split(","))

    rows = []
    print(f"{'n':>3} {'c':>4} {'seed':>4} {'edges':>6} {'E_0':>5} {'phi':>4} "
          f"{'minsum':>8} {'Δ':>6}  判别")
    for n in (8, 9, 10):
        if n > nmax:
            continue
        for c in cs:
            for seed in range(nseeds):
                adj, src, dst, rev = build_instance(n, c, seed)
                if len(src) == 0:
                    continue
                _, E0 = cv.brute_force_Z_E0(adj, beta=1.0)
                phi = exact_phi(n, adj)
                Ems, info = minsum_loopy(adj, src, dst, rev)
                d = Ems - E0
                verdict = "OK" if abs(d) < 0.5 else ("偏小" if d < 0 else "偏大")
                rows.append(dict(n=n, c=c, seed=seed, edges=len(src) // 2,
                                 E0=int(E0), phi=int(phi), minsum=float(Ems),
                                 diff=float(d), iters=info["iters"],
                                 diff_conv=float(info["diff"]),
                                 verdict=verdict))
                print(f"{n:3d} {c:4.1f} {seed:4d} {len(src)//2:6d} {E0:5d} "
                      f"{phi:4d} {Ems:8.3f} {d:+6.2f}  {verdict}", flush=True)

    out = _out("cavity", "instance_bp_minsum.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(dict(rows=rows), fh, ensure_ascii=False, indent=1)
    print(f"\nsaved: {out}")
    # 汇总
    ds = np.array([r["diff"] for r in rows], dtype=float)
    print(f"Δ = minsum − E_0 : 均值 {ds.mean():+.4f}, "
          f"|Δ|>0.5 的比例 {np.mean(np.abs(ds) > 0.5):.2%} "
          f"({int(np.sum(np.abs(ds) > 0.5))}/{len(ds)})")


if __name__ == "__main__":
    main()
