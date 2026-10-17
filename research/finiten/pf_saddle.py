"""R1061: H_q(kappa) 的 saddle-point 精确提取 (F26 核心).

精确一阶矩 (R1059 验证):
  E[N_k] = C(n,k) * S(k),  S(k) = Σ_e N0pf(k,e) p^e q^{C(k,2)-e},  p=c/n, q=1-p.

把 H_q 的提取分成两步:
  (A) N0pf(k,e) 的率函数 g(xi) := lim (1/k) log N0pf(k, e=xi*k)  -- 纯图论量.
  (B) saddle: H_q(kappa) = H_bin(kappa) + (1/n) log S(kappa*n).

(A) 用小 k 精确值外推 (k<=7 已有) + 已知 EGF 机器 (t/u) 交叉验证.
(B) 直接数值 saddle.

关键洞察 (R1061 推导): 
  N0pf(k, e=xi k) 在 xi = O(1) 且 e = O(1) 区 --- 对 E[N_k] 的贡献:
    log[ N0pf(k,e) p^e q^{C(k,2)-e} ]
    = log N0pf(k,e) + e(log c - log n) - (C(k,2)-e)(c/n) + O(n^{-1})   [因 -log(1-p)=p+O(p^2)]
    = log N0pf(k,e) + e log c - e log n - c kappa^2 n/2 + c e
  e = O(1) 时: log N0pf(k,e) 与 e log n 的竞争决定 saddle.
  但 -e log n 压制任何 e >= 1 当 n 大!  => saddle 在 e = O(1) 但需精确比较.

  更稳健: 定义 phi(e) = log N0pf(k,e) + e*log(c/n) - (C(k,2)-e)*log(1/(1-p))
  数值求 max over e.
"""
import json
import glob
import math
import itertools
from collections import defaultdict

import numpy as np


def is_pf(k, edges):
    parent = list(range(k))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for u, v in edges:
        ru, rv = find(u), find(v)
        if ru != rv:
            parent[ru] = rv
    ec, vs = defaultdict(int), defaultdict(set)
    for i in range(k):
        vs[find(i)].add(i)
    for u, v in edges:
        ec[find(u)] += 1
    return all(ec[r] <= len(vs[r]) for r in vs)


TABS = {}
for k in range(1, 8):
    pairs = list(itertools.combinations(range(k), 2))
    E = len(pairs)
    cnt = defaultdict(int)
    for mask in range(1 << E):
        es = [pairs[i] for i in range(E) if (mask >> i) & 1]
        if is_pf(k, es):
            cnt[len(es)] += 1
    TABS[k] = cnt


def S_exact(k, c, n):
    """Σ_e N0pf(k,e) p^e q^{C(k,2)-e}  (log 域, 用精确小 k 表)."""
    p = c / n
    out = -np.inf
    terms = []
    for e, v in TABS[k].items():
        lg = math.log(v) + e * math.log(p) + (math.comb(k, 2) - e) * math.log1p(-p)
        terms.append(lg)
    if not terms:
        return -np.inf
    arr = np.array(terms)
    mx = arr.max()
    return mx + math.log(np.exp(arr - mx).sum())


def main():
    print("R1061: 小 k 区 H_q 的直接计算 (精确 N0pf, 无 saddle 近似)", flush=True)
    print("验证: 对 n=26/24 的精确谱, 用公式 H_q = (1/n)[log C(n,k) + log S(k)] 复现", flush=True)
    for nmax, c in ((26, 3.0), (24, 4.0)):
        recs = [json.load(open(f, encoding="utf-8"))
                for f in sorted(glob.glob(f"decycling_results/finiten/pf_entropy_exact_n{nmax}_c{int(c*10)}_*.json"))]
        L = min(len(d["Npf"]) for d in recs)
        Mp = np.mean([np.asarray(d["Npf"], dtype=float)[:L] for d in recs], axis=0)
        print(f"\n=== c={c} n={nmax} S={len(recs)} ===", flush=True)
        print(" k | (1/n)log N_k 观测 | 公式 (1/n)[logC+logS] | 差", flush=True)
        for k in range(2, min(8, L)):
            if k not in TABS:
                break
            obs = math.log(Mp[k]) / nmax
            lgS = S_exact(k, c, nmax)
            pred = (math.log(math.comb(nmax, k)) + lgS) / nmax
            print(f" {k} | {obs:.6f} | {pred:.6f} | {obs-pred:+.2e}", flush=True)

    # N0pf 率函数
    print("\n--- N0pf(k,e) 的率函数 g(xi)=(1/k)logN0pf(k, xi*k), 小 k 外推 ---", flush=True)
    print(" xi   k=4      k=5      k=6      k=7    ", flush=True)
    for e in range(1, 8):
        row = []
        for k in range(4, 8):
            if e <= k and e in TABS[k]:
                row.append(f"{math.log(TABS[k][e])/k:.4f}")
            else:
                row.append("  --  ")
        print(f" e={e}: " + "  ".join(row), flush=True)


if __name__ == "__main__":
    main()
