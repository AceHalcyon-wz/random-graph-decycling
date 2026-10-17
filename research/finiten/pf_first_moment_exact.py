"""R1059: E[N_k] 的精确一阶矩公式与观测的定量比较 (F26 的正确解析路线).

精确公式 (无近似, 标准一阶矩):
  E[N_k] = C(n,k) * P_{G(k,p)}[ 随机 k-顶点图是伪森林 ],   p = c/n (或 m/C(n,2))
         = C(n,k) * [ Σ_e N0pf(k,e) p^e (1-p)^{C(k,2)-e} ]
  其中 N0pf(k,e) = #(k 标号顶点, e 边) 的伪森林图 (图论量, 与 n,c 无关).

N0pf(k,e) 的精确计算 (小 k, 用 Prüfer/生成函数 或 直接枚举):
  k <= 7: 直接枚举 2^C(k,2) 图, 判伪森林 (C(7,2)=21, 2^21=2e6 可接受)
  k <= 9: 用分量分解 EGF (树 + 单环), 系数提取
本脚本用直接枚举算 N0pf(k,e) (k<=7), 与观测 N_k/C(n,k) 比较, 验证公式.

验证目标: 公式给出的 P(伪森林) 与观测 N_k/C(n,k) 一致 (在多种子均值意义下,
          k<=6 的统计噪声小因 N_k/C(n,k) ~ 1).
"""
import json
import glob
import math
import itertools
import numpy as np
from collections import defaultdict


def is_pseudoforest(k, edges):
    """k 顶点, edges 列表 (0-indexed); 伪森林 <=> 每分量 e<=v."""
    parent = list(range(k))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    ecount = defaultdict(int)
    vset = defaultdict(set)
    for u, v in edges:
        ru, rv = find(u), find(v)
        if ru != rv:
            parent[ru] = rv
    # 重新统计根
    for i in range(k):
        r = find(i)
        vset[r].add(i)
    # 边归属
    for u, v in edges:
        r = find(u)
        ecount[r] += 1
    for r in vset:
        if ecount[r] > len(vset[r]):
            return False
    return True


def N0pf_table(k):
    """返回 e -> #伪森林 (k 标号顶点, e 边)."""
    pairs = list(itertools.combinations(range(k), 2))
    E = len(pairs)
    cnt = defaultdict(int)
    for mask in range(1 << E):
        es = [pairs[i] for i in range(E) if (mask >> i) & 1]
        if is_pseudoforest(k, es):
            cnt[len(es)] += 1
    return cnt


def main():
    print("R1059: 精确一阶矩公式检验", flush=True)
    # 预计算 N0pf
    tabs = {}
    for k in range(1, 8):
        tabs[k] = N0pf_table(k)
        tot = sum(tabs[k].values())
        print(f" k={k}: #伪森林 k-图 = {tot} / 2^C(k,2)={2**math.comb(k,2)}   e-dist={dict(sorted(tabs[k].items()))}", flush=True)

    # 与观测比较
    for nmax, c in ((26, 3.0), (24, 4.0)):
        recs = [json.load(open(f, encoding="utf-8"))
                for f in sorted(glob.glob(f"decycling_results/finiten/pf_entropy_exact_n{nmax}_c{int(c*10)}_*.json"))]
        L = min(len(d["Npf"]) for d in recs)
        Mp = np.mean([np.asarray(d["Npf"], dtype=float)[:L] for d in recs], axis=0)
        print(f"\n=== c={c} n={nmax} S={len(recs)} ===", flush=True)
        print(" k | N_k/C(n,k) 观测 | P_theory(p=c/n) | P_theory(p=m/C(n,2)) | diff1 | diff2", flush=True)
        for mdeg in [0, 1]:
            pass
        pm = np.mean([d["m"] for d in recs]) / (nmax * (nmax - 1) / 2)
        pp = c / nmax
        for k in range(2, min(8, L)):
            if k not in tabs:
                break
            Cn = math.comb(nmax, k)
            obs = Mp[k] / Cn
            for label, p in (("c/n", pp), ("m/C", pm)):
                P = 0.0
                for e, cnt in tabs[k].items():
                    if e > math.comb(k, 2):
                        continue
                    P += cnt * p**e * (1 - p)**(math.comb(k, 2) - e)
                if label == "c/n":
                    P1 = P
                else:
                    P2 = P
            print(f" {k} | {obs:.6f} | {P1:.6f} | {P2:.6f} | {obs-P1:+.2e} | {obs-P2:+.2e}", flush=True)


if __name__ == "__main__":
    main()
