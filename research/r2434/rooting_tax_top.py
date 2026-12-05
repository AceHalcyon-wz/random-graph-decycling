# -*- coding: utf-8 -*-
"""
R2434-A：顶层"有根税"的定标 —— 判定行列式载体在 \mathcal A_K 上是否可能低税

量：
  N_K   = #最大伪森林
  R_K   = sum_{A in A_K} prod_C |C|              （有根/矩阵—森林型权重）
  M_K   = sum_{A in A_K} 2^{u(A)} prod_C |C|     （1-定向重数）
  以及 A in A_K 的分量尺寸剖面与 u(A)
判据：若 (1/n)log R_K 有正极限 gamma>0，则任何"有根"行列式载体在顶层都付 e^{gamma n}，
      载体判据 (R2433-A(ii)) 的 (b) 必失败 —— 行列式类 Q1 被排除。

全 2^n 子集：e(A) 向量化 + 子集极大 zeta 变换。
"""
import json
import math
import os
import random

import numpy as np

OUT = os.path.join("decycling_results", "finiten", "r2434_rooting_tax_top.json")


def sample_edges(n, c, rng):
    p = c / n
    edges = []
    mc = n * (n - 1) // 2
    log1mp = math.log1p(-p)
    idx = -1
    while True:
        idx += 1 + int(math.log(1.0 - rng.random()) / log1mp)
        if idx >= mc:
            break
        u = int((1 + math.sqrt(1 + 8 * idx)) / 2)
        while u * (u - 1) // 2 > idx:
            u -= 1
        while (u + 1) * u // 2 <= idx:
            u += 1
        v = idx - u * (u - 1) // 2
        edges.append((u, v))
    return edges


def profile(adjmask, mask, n):
    """返回 (分量数, 分量尺寸列表, 是否每个分量 e<=v)"""
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for v in range(n):
        if not (mask >> v) & 1:
            continue
        nb = adjmask[v] & mask
        w = 0
        while nb:
            if nb & 1:
                ra, rb = find(v), find(w)
                if ra != rb:
                    parent[ra] = rb
            nb >>= 1
            w += 1
    comp = {}
    for v in range(n):
        if (mask >> v) & 1:
            comp.setdefault(find(v), []).append(v)
    return list(comp.values())


def run(n, c, rng):
    edges = sample_edges(n, c, rng)
    adj = [0] * n
    for (u, v) in edges:
        adj[u] |= (1 << v)
        adj[v] |= (1 << u)
    size = 1 << n
    A = np.arange(size, dtype=np.int32)
    e = np.zeros(size, dtype=np.int16)
    for v in range(n):
        sel = ((A >> v) & 1).astype(bool)
        e[sel] += np.bitwise_count(adj[v] & A[sel]).astype(np.int16)
    e //= 2
    pc = np.bitwise_count(A).astype(np.int16)
    ex = e - pc
    M = ex.copy()
    for v in range(n):
        step = 1 << v
        Mv = M.reshape(-1, 2, step)
        np.maximum(Mv[:, 1, :], Mv[:, 0, :], out=Mv[:, 1, :])
    pf = M <= 0
    cnt = np.bincount(pc[pf], minlength=n + 1)
    K = int(max(k for k in range(n + 1) if cnt[k] > 0))
    Nk = int(cnt[K])
    idxs = np.flatnonzero(pf & (pc == K))
    logR = 0.0
    R = 0
    Msum = 0
    sizes_all = []
    for i in idxs:
        mask = int(i)
        comps = profile(adj, mask, n)
        szs = [len(cc) for cc in comps]
        sizes_all.extend(szs)
        prod = 1
        for s in szs:
            prod *= s
        R += prod
        eA = int(e[i])
        t = K - eA  # 树分量数
        uu = len(szs) - t
        Msum += (2 ** uu) * prod
    return {
        "n": n, "c": c, "K": K, "N_K": Nk,
        "logN_over_n": math.log(Nk) / n if Nk else None,
        "R_K": R, "logR_over_n": math.log(R) / n if R else None,
        "M_K": Msum, "logM_over_n": math.log(Msum) / n if Msum else None,
        "tax_per_vertex": (math.log(R) - math.log(Nk)) / n if (R and Nk) else None,
        "mean_comp_size": (sum(sizes_all) / len(sizes_all)) if sizes_all else None,
        "frac_vertices_nonSingle": None,
    }


def main():
    rng = random.Random(20261126)
    rows = []
    for c in (2.0, 3.0, 4.0):
        for n in (16, 18, 20, 22, 24):
            if c == 2.0 and n > 22:
                continue
            r = run(n, c, rng)
            rows.append(r)
            print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()},
                             ensure_ascii=False), flush=True)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump({"rows": rows}, f, ensure_ascii=False, indent=1)
    print("saved", OUT)


if __name__ == "__main__":
    main()
