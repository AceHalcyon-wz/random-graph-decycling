"""R1055: ER 伪森林一阶矩 H_q(kappa) 的正确构造 (修正 R1053 的鞍点错误).

R1053 的错误: 把 t[m] (对数系数) 经 lse 求和当 log T(x), 并除 m!, 导致
H~577 的无意义值 (D-77). 正确构造如下.

标准 ER 一阶矩 (局部弱收敛 + 组合):
  E[N_k] = C(n,k) * E[ 1{G[A] 是伪森林} ]
其中 A 是固定的 k-子集 (欲成为伪森林的顶点集). 用配置模型/局部性:
  G[A] 的边数 e(A) ~ 超几何/Poisson; G[A] 是伪森林 <=> 每个分量 e<=v,
  等价于 e(A) <= k - (# 分量) ... 更实用: 用 "分量分解" 生成函数.

正确 EGF 路线 (与 pf_unicyclic_profile 一致的语义):
  设 t[m]: 树分量 EGF 对数系数, u[m]: 单环分量 EGF 对数系数 (来自同一机器).
  伪森林 = 树分量集 ∪ 单环分量集.
  一个伪森林子图 F 有 v(F) 个顶点, e(F) 条边. A 在 F 上有 v(F) 个顶点.
  条件 G[A] ⊆ F: 这要求 A 的 v(F) 个顶点全部在 A 内, 且 F 的所有边在 G 内.
  E[N_k] = Σ_F [C(n,k)] * P(F ⊆ G) * 1{A = V(F), |A|=k}... 不对.

正确的"特定 A"一阶矩 (最清晰, 直接算):
  固定 A (|A|=k). G[A] 是伪森林的概率. 用局部弱收敛:
    G[A] 的边数 e ~ Binom 近似 Poisson(m * p) with p=(k/n)^2=(kappa)^2  (m=cn/2)
    => e ~ Poisson(c kappa^2 n / 2)
    但 e 的分布不是全部: 给定 e, 还需条件于"是伪森林"这一结构条件.
  精确: P(G[A] 伪森林) = E_{(d_i)} [ N0(A) * pairing ], 用纯组合:
    以 G(n,p) 视角, p=c/n:
      P(G[A] 伪森林) = Σ_F P(F 恰好 = G[A]) 对所有伪森林 F on A
                     = Σ_F p^{e(F)} (1-p)^{C(k,2)-e(F)}
    这是 k-顶点图的"伪森林生成多项式"在 p=c/n 处的求值!
  => E[N_k] = C(n,k) * Σ_{F on k vtx, F 伪森林} p^{e(F)}(1-p)^{C(k,2)-e(F)}

  令 Pasch(F) 部分: 伪森林的 (v,e) 计数 N0[k,e] (已知机器) =>
    E[N_k] = C(n,k) * Σ_e N0[k,e] * p^e (1-p)^{C(k,2)-e} * [e(F)=e 的伪森林数]
  但 N0[k,e] 在标号图上是精确的! 所以:
    E[N_k] = Σ_e N0[k,e] * p^e * (1-p)^{C(k,2)-e}
  这正是 p=c/n 下"随机图 G[A] 是伪森林"的期望数, 而 N_k 本身就是随机变量,
  所以 E[N_k] 也等于上式! (因为线性性: E[N_k]=Σ_A P(A 诱导伪森林))

  更简单: E[N_k] = C(n,k) * P(G[A] 伪森林).
  用 N0[k,e] = #A 使得 e(G[A])=e  (精确计数, 但我们只有小 n).
  理论上: P(G[A] 伪森林) = Σ_e P(e(k) = e) * [e <= k - 1] * ...
  实际上"诱导子图有 e 条边"的分布 = Binom(C(k,2), p):
    P(G[A] 有 e 条边) = C(C(k,2), e) p^e (1-p)^{C(k,2)-e}
  伪森林条件 = 边集是伪森林 (Pasch 结构). 给定 e, 概率 = (伪森林 e-边图数)/(C(k,2) choose e).
  => P(A 诱导伪森林) = Σ_e [N0_pf[k,e] / C(C(k,2),e)] * C(C(k,2),e) p^e (1-p)^{...}
                      = Σ_e N0_pf[k,e] p^e (1-p)^{C(k,2)-e}
  其中 N0_pf[k,e] = #(k 顶点, e 边) 的伪森林 (标号).  这是个 k-图的纯组合量!

  率函数: H_q(kappa) = lim (1/n) log E[N_k], k=n kappa.
    log C(n,k) ~ n*(-kappa log kappa - (1-kappa)log(1-kappa)) = n*H_bin(kappa)
    log P 部分: 主导由 saddle in e:
      maximize_e [ log N0_pf[k,e] + e log p + (C(k,2)-e) log(1-p) ]
    用 e ~ (c/2) kappa^2 n / ... (p=C(k,2), 期望 e = C(k,2) p ≈ k^2 c/(2n) = c kappa^2 n/2)
  若 G[A] 是稀疏的 (e << C(k,2)), (1-p)^{C(k,2)-e} ≈ exp(-C(k,2) p) = exp(-c kappa^2 n/2 + ...).
  => H_q(kappa) = H_bin(kappa) - c kappa^2/2 + [ (1/n) log N0_pf[k, e*] ] ...
  但第二项 log N0_pf/n -> ? 这才是 t/u 机器要给的量.

  精确: 令 n kappa = k, e = kappa_e n. N0_pf[k,e] 的率函数 = ?
  在 k-顶点图上, e-边伪森林数 / C(C(k,2),e) = P(随机 e-边图是伪森林).
  这个概率 = exp(-k * I_pf(e/k)) 型 (k 个顶点, e 条边的随机图的伪森林概率).
  所以 (1/n) log N0_pf = (k/n) log C(C(k,2),e)/k + (k/n)(1/k)log P...
  
  实现路线 (数值可行, 精确到 n=26 已有 N0; 但此处要极限率函数):
  用 t/u 机器直接算 EGF 系数:
    T(w) = Σ_m e^{t[m]} w^m / m!  (?),  需要确认 t 是否已含 1/m!.

结论: 先做 (I) 用精确 N0_pf 数据核对率函数公式, 再决定机器改造.
本脚本执行 (I): 用精确谱数据检验 E[N_k] 的 p=c/n 公式.
"""
import json
import glob
import math
from collections import defaultdict

import numpy as np


def main():
    print("R1055 (I): 用精确 N_k 检验 H_q(kappa) 的率函数候选公式", flush=True)
    for c in (3.0, 4.0):
        recs = []
        for f in sorted(glob.glob(f"decycling_results/finiten/pf_entropy_exact_n*_c{int(c*10)}_*.json")):
            d = json.load(open(f, encoding="utf-8"))
            if abs(d.get("c", -1) - c) < 1e-9:
                recs.append(d)
        byn = defaultdict(list)
        for d in recs:
            byn[d["n"]].append(d)
        print(f"\n=== c={c} (kappa_q={recs[0]['kappa_q']:.4f}) ===", flush=True)
        print(" n   k/n     H_n^data   H_n^data/n  Hbin(k/n)  Hbin-c*kap^2/2  resid", flush=True)
        for n in sorted(byn):
            if n < 16:
                continue
            for d in byn[n][:1]:
                a = np.asarray(d["Npf"], dtype=float)
                L = len(a)
                for k in range(int(0.4 * n), min(L, n + 1)):
                    if a[k] <= 0:
                        continue
                    kap = k / n
                    H = math.log(a[k]) / n
                    Hbin = -(kap * math.log(kap) + (1 - kap) * math.log(1 - kap))
                    cand = Hbin - c * kap * kap / 2
                    print(f"{n:>3} {kap:.4f}  {math.log(a[k]):10.3f}  {H:.4f}    {Hbin:.4f}   {cand:.4f}   {H-cand:+.4f}", flush=True)


if __name__ == "__main__":
    main()
