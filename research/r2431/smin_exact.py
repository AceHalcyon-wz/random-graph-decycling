# -*- coding: utf-8 -*-
"""
R2431-A(vi) : 精确 s_min 与上界 (1+eps)log_c n 的有限 n 对照（口径: s_min=min{|B|: e(B)>|B|}）

剪枝: e(B)>|B| 的见证满足 min degree >=2（R2430-A(ii)），故只需检验
      "每个顶点在 G[B] 内度 >=2" 的子集。
"""
import itertools
import json
import math
import os
import random

OUT = os.path.join("decycling_results", "finiten", "r2431_smin_exact.json")


def sample_er(n, c, rng):
    p = c / n
    adjmask = [0] * n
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
        adjmask[u] |= (1 << v)
        adjmask[v] |= (1 << u)
    return adjmask


def smin_exact(adjmask, bmax=7):
    n = len(adjmask)
    for b in range(1, bmax + 1):
        found = False
        for comb in itertools.combinations(range(n), b):
            mask = 0
            for v in comb:
                mask |= (1 << v)
            ok = True
            for v in comb:
                if (adjmask[v] & mask).bit_count() < 2:
                    ok = False
                    break
            if not ok:
                continue
            e2 = 0
            for v in comb:
                e2 += (adjmask[v] & mask).bit_count()
            if e2 // 2 > b:
                found = True
                break
        if found:
            return b
    return None


def main():
    rng = random.Random(20261122)
    rows = []
    for c in (2.0, 3.0, 4.0):
        for n in (12, 16, 20, 24, 30, 36):
            vals = []
            for sd in range(8):
                adj = sample_er(n, c, rng)
                vals.append(smin_exact(adj))
            L = math.log(n) / math.log(c)
            bound = 1.5 * L + 2 * math.log(math.log(n)) / math.log(c) + 1
            rows.append({
                "n": n, "c": c, "log_c_n": round(L, 4),
                "smin_values": vals,
                "smin_max": max([v for v in vals if v is not None], default=None),
                "bound_1.5L+2loglog+1": round(bound, 3),
                "violations": sum(1 for v in vals if v is not None and v > bound),
            })
            print(json.dumps(rows[-1], ensure_ascii=False), flush=True)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump({"rows": rows}, f, ensure_ascii=False, indent=1)
    print("saved", OUT)


if __name__ == "__main__":
    main()
