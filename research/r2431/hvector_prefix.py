# -*- coding: utf-8 -*-
"""
R2431-A(vii) : h-向量前缀自由性与 h_{s_min} 的 e^{o(n)} 界（精确整数门）

对 n<=12 的 ER 实例:
  - 全 2^n 子集枚举得 N_k (k=0..K),  E_0=n-K,  s_min=min{|B|:e(B)>|B|}
  - Q(w)=sum_k N_k w^k (1-w)^{K-k} = sum_j h_j w^j  (精确整数)
  - 检验: j<s_min 时 N_j=C(n,j) (从而 h_j=binom(E_0+j-1,j));
          h_{s_min} = binom(E_0+s_min-1,s_min) - w_{s_min},  w_{s_min}=C(n,s_min)-N_{s_min}
  - 报告 w_{<=L+} 的期望标度（Markov 上界）
输出 decycling_results/finiten/r2431_hvector_prefix.json
"""
import json
import math
import os
import random
from math import comb

OUT = os.path.join("decycling_results", "finiten", "r2431_hvector_prefix.json")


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


def spectrum(n, edges, bmax=7):
    adj = [0] * n
    for (u, v) in edges:
        adj[u] |= (1 << v)
        adj[v] |= (1 << u)
    Nk = [0] * (n + 1)
    for mask in range(1 << n):
        # 伪森林: 每个分量 e<=v
        k = mask.bit_count()
        # 并查集判伪森林
        parent = list(range(n))
        ok = True

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        ecount = 0
        mm = mask
        while mm:
            v = (mm & -mm).bit_length() - 1
            mm ^= (1 << v)
            nb = adj[v] & mask
            while nb:
                w = (nb & -nb).bit_length() - 1
                nb ^= (1 << w)
                if w > v:
                    ecount += 1
                    ra, rb = find(v), find(w)
                    if ra == rb:
                        # 该分量成环: 记录环数
                        pass
                    else:
                        parent[ra] = rb
        # 逐分量判 e_C <= v_C
        comp_e = {}
        comp_v = {}
        mm = mask
        while mm:
            v = (mm & -mm).bit_length() - 1
            mm ^= (1 << v)
            r = find(v)
            comp_v[r] = comp_v.get(r, 0) + 1
            nb = adj[v] & mask
            cnt = 0
            while nb:
                w = (nb & -nb).bit_length() - 1
                nb ^= (1 << w)
                if w > v:
                    comp_e[r] = comp_e.get(r, 0) + 1
        for r, vv in comp_v.items():
            if comp_e.get(r, 0) > vv:
                ok = False
                break
        if ok:
            Nk[k] += 1
    return Nk, adj


def smin_from_Nk(Nk, n, bmax=7):
    for b in range(1, bmax + 1):
        if Nk[b] != comb(n, b):
            return b
    return None


def main():
    rng = random.Random(20261123)
    rows = []
    for c in (2.0, 3.0, 4.0):
        for n in (8, 10, 12):
            for sd in range(4):
                edges = sample_edges(n, c, rng)
                Nk, adj = spectrum(n, edges)
                if max(Nk) == 0:
                    continue
                K = max(k for k in range(n + 1) if Nk[k] > 0)
                E0 = n - K
                s = smin_from_Nk(Nk, n)
                if s is None:
                    continue

                def binom_pref(E0, j):
                    if j == 0:
                        return 1
                    return comb(E0 + j - 1, j) if E0 >= 1 else 0

                # h_j = sum_{k<=j} N_k (-1)^{j-k} C(K-k, j-k)
                h = []
                for j in range(K + 1):
                    val = 0
                    for k in range(0, min(j, K) + 1):
                        val += Nk[k] * ((-1) ** (j - k)) * comb(K - k, j - k)
                    h.append(val)
                # 检验
                chk_prefix = all(h[j] == binom_pref(E0, j) for j in range(0, s))
                w_s = comb(n, s) - Nk[s]
                chk_s = (h[s] == binom_pref(E0, s) - w_s)
                rows.append({"n": n, "c": c, "sd": sd, "K": K, "E0": E0, "s_min": s,
                             "w_s_min": w_s, "h_s_min": h[s] if s < len(h) else None,
                             "prefix_formula_ok": chk_prefix, "h_s_formula_ok": chk_s,
                             "N_K": Nk[K]})
                print(json.dumps(rows[-1], ensure_ascii=False), flush=True)
    bad = [r for r in rows if not (r["prefix_formula_ok"] and r["h_s_formula_ok"])]
    print("violations:", len(bad), "of", len(rows), flush=True)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump({"rows": rows, "violations": len(bad)}, f, ensure_ascii=False, indent=1)
    print("saved", OUT)


if __name__ == "__main__":
    main()
