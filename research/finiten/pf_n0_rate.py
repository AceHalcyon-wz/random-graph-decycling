"""R1060: N0pf(k,e) 的率函数 (F26 的真正目标机器).

精确一阶矩 (R1059 已验证到 1e-3):
  E[N_k] = C(n,k) * P_{G(k,p)}[伪森林],  p = c/n, k = kappa n
         = C(n,k) * Σ_e N0pf(k,e) p^e (1-p)^{C(k,2)-e}

  =>  (1/n) log E[N_k] = H_bin(kappa) + (1/n) log P[...]
  而 P[...] 主导指数: 用 saddle_e
     log P ≈ max_e [ log N0pf(k,e) + e log p + (C(k,2)-e) log(1-p) ]
  令 e = eps*k  (伪森林 e <= k),  k = kappa*n, p = c/n:
     e log p ≈ eps*kappa*n*(log c - log n)
     (C(k,2)-e) log(1-p) ≈ -p*(C(k,2)-e) = -(c/n)*(kappa^2 n^2/2 - eps kappa n)
                          ≈ -c kappa^2 n/2 + c eps kappa
     log N0pf(k,e) = k * h_n0(eps)  (率函数, h_n0 待定)  -- 这是我们要求的
  => H_q(kappa) = H_bin(kappa) - c kappa^2/2 + max_eps [ kappa*h_n0(eps) + kappa*eps*(-log n) + c*eps*kappa ] ...
  
  注意 -kappa*eps*log n 发散 -> 需要 eps -> 0!  即 saddle 在 eps = O(1/log n).
  => 伪森林的稀疏边密度: e/(kappa n) -> 0.
  这解释了为什么 (1/n)log E[N_k] 主要由 H_bin - c kappa^2/2 + o(1) 给出,
  且 o(1) 项 = (1/n)log[ Σ_e N0pf(k,e) (c/n)^e ... ] 的 e=O(1) 区域.

  更精确: 令 e = O(1) (固定), 则
     log N0pf(k,e) ≈ e log k - log e! + O(1/k)  (稀疏: 主要是树森林+少量环)
     因为 k 顶点的 e-边伪森林, 主导是"e 条边的森林" => C(k,2e)*(2e-1)!! 型
     实际上 e 边森林数 = C(k, e) * k^{e-1} * ... (Cayley 推广)
  => P ≈ Σ_e N0pf(k,e) p^e, 主导 e = O(1)
  => (1/n) log P ≈ (1/n) log( N0pf(k, e*) p^{e*} )
  
  本脚本: 用精确小 k 的 N0pf(k,e) (k<=7 直接枚举; k 大用 EGF 机器)
          提取 (1/k) log N0pf(k,e) 的率函数, 并代入 saddle 求 H_q.
"""
import json
import math
import itertools
from collections import defaultdict

import numpy as np


def is_pseudoforest(k, edges):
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
    ecount = defaultdict(int)
    vset = defaultdict(set)
    for i in range(k):
        vset[find(i)].add(i)
    for u, v in edges:
        ecount[find(u)] += 1
    return all(ecount[r] <= len(vset[r]) for r in vset)


def N0pf_table(k):
    pairs = list(itertools.combinations(range(k), 2))
    E = len(pairs)
    cnt = defaultdict(int)
    for mask in range(1 << E):
        es = [pairs[i] for i in range(E) if (mask >> i) & 1]
        if is_pseudoforest(k, es):
            cnt[len(es)] += 1
    return cnt


def main():
    print("R1060: N0pf(k,e) 的率函数与 H_q 的解析提取", flush=True)
    tabs = {}
    for k in range(1, 8):
        tabs[k] = N0pf_table(k)
        print(f"\nk={k}: N0pf(k,e) 对 e=0..{max(tabs[k])}", flush=True)
        for e in sorted(tabs[k]):
            v = tabs[k][e]
            print(f"   e={e:>2}: N0={v:>12}  (1/k)logN0={math.log(v)/k:.4f}  e/k={e/k:.4f}", flush=True)

    # 检验: 小 e 区 N0pf(k,e) 的形态
    print("\n--- 小 e 区: N0pf(k,e) vs 森林数 (e 边森林 = ?) ---", flush=True)
    print(" 理论: e 边 k 顶点森林数 = C(k, 2e)*(2e-1)!! * ... 严格: 用 Cayley 树计数", flush=True)
    print(" 简化检查: N0pf(k,1) 应 = C(k,2)  (= 单边图数)", flush=True)
    print("          N0pf(k,2) 应 = C(k,2)CHOOSE2 (= 两条独立边) + 0 (两邻边是路径, 是伪森林! 但 e=2,v=3<=3 OK)", flush=True)
    for k in range(3, 9):
        c2 = math.comb(k, 2)
        e2_indep = math.comb(c2, 2)
        print(f"  k={k}: N0pf(k,1)={tabs[k].get(1)} vs C(k,2)={c2}  "
              f"| N0pf(k,2)={tabs[k].get(2)} vs C(C(k,2),2)={e2_indep}", flush=True)


if __name__ == "__main__":
    main()
