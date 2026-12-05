# -*- coding: utf-8 -*-
"""
Bernstein/falling-factorial 恒等式门：
  Q(w)=sum_k N_k w^k(1-w)^{K-k}=sum_j h_j w^j=sum_k (N_k/C(K,k)) B_k^K(w)
  故 Q^{(m)}(1)=sum_j (j)_m h_j = (K!/(K-m)!)*Delta^m [N/C(K,.)]_{K-m}
  特别 m=1: sum_j j h_j = K N_K - N_{K-1}
对 n<=11 的随机 ER 图精确核验（全 2^n 子集）。
"""
import json
import math
import os
import random
from math import comb

OUT = os.path.join("decycling_results", "finiten", "r2431_bernstein_identity.json")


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


def spectrum(n, edges):
    adj = [0] * n
    for (u, v) in edges:
        adj[u] |= (1 << v)
        adj[v] |= (1 << u)
    Nk = [0] * (n + 1)
    for mask in range(1 << n):
        k = mask.bit_count()
        # 逐分量 e_C<=v_C
        parent = list(range(n))

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        mm = mask
        while mm:
            v = (mm & -mm).bit_length() - 1
            mm ^= (1 << v)
            nb = adj[v] & mask
            while nb:
                w = (nb & -nb).bit_length() - 1
                nb ^= (1 << w)
                if w > v:
                    ra, rb = find(v), find(w)
                    if ra != rb:
                        parent[ra] = rb
        comp_v, comp_e = {}, {}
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
        ok = all(comp_e.get(r, 0) <= vv for r, vv in comp_v.items())
        if ok:
            Nk[k] += 1
    return Nk


def main():
    rng = random.Random(20261125)
    rows, viol = [], 0
    for c in (2.0, 3.0, 4.0):
        for n in (8, 10, 11):
            for sd in range(3):
                edges = sample_edges(n, c, rng)
                Nk = spectrum(n, edges)
                K = max(k for k in range(n + 1) if Nk[k] > 0)
                if K == 0 or K >= n:
                    continue
                h = []
                for j in range(K + 1):
                    v = 0
                    for k in range(0, min(j, K) + 1):
                        v += Nk[k] * ((-1) ** (j - k)) * comb(K - k, j - k)
                    h.append(v)
                ok_all = True
                for m in range(1, min(K, 4) + 1):
                    lhs = sum((math.factorial(j) // math.factorial(j - m)) * h[j]
                              for j in range(m, K + 1))
                    s = 0
                    for r in range(0, m + 1):
                        s += (-1) ** r * comb(m, r) * Nk[K - r] / comb(K, K - r)
                    rhs = (math.factorial(K) // math.factorial(K - m)) * s
                    if abs(lhs - rhs) > 1e-6:
                        ok_all = False
                m1 = (K * Nk[K] - Nk[K - 1]) == sum(j * h[j] for j in range(K + 1))
                rows.append({"n": n, "c": c, "K": K, "N_K": Nk[K], "N_Km1": Nk[K - 1],
                             "h": h, "m1_ok": m1, "all_m_ok": ok_all})
                if not (m1 and ok_all):
                    viol += 1
                print(json.dumps(rows[-1], ensure_ascii=False), flush=True)
    print("violations", viol, "of", len(rows))
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump({"rows": rows, "violations": viol}, f, ensure_ascii=False, indent=1)
    print("saved", OUT)


if __name__ == "__main__":
    main()
