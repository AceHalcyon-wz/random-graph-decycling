# -*- coding: utf-8 -*-
"""Append-only workspace memory note for the R2192-A arc."""
import io
import os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
P = os.path.join(ROOT, ".workbuddy", "memory", "2026-11-05.md")
os.makedirs(os.path.dirname(P), exist_ok=True)

NOTE = r'''

## R2192-A 弧（深挖 2189 与跨领域反哺；P1a 仍未闭合）

动机：用户要求重新理解权威文档中未被利用的细节并做跨领域反哺。重读命中 §10.4 的"内点恒等式"判据（有限 t、lambda=0、非顶壳、两侧显式非负）与 R1745-A 的 e(A)=|A|-t(A)，此前各弧都未据此造出恒等式；R1207-F（arboreal gas 等于随机连通划分）、R1747-C（Gupta 的分量数矩接口）、X2（局部 LDP 加指数倾斜，未判死）共同指向按边活度倾斜。

数学产出（全部写入 R2192-A，一个 R 块）：
1. 树槽判据：A+v pf 等价于 d_A(v) <= t_conn(v)+1；极伪森林外部点 d >= t_conn+2，R2177-A 的 2-支配是 t_conn=0 特例。PROVED，3 行环秩证明。
2. e(A)=|A|-t(A)；t(A)=sum_B(deg-1)-r(G)-e(G[B])；F_K(lambda) 的系数是补集局部泛函 J(B) 的分布，e_min(K)=m-J_max。PROVED。
3. 内点望远镜（本弧核心）：F_k(lambda)=binom(n,k) prod_{j<k} pi_j(lambda) 对**每个** k<=k_max 与每个 lambda>0 精确；lambda=1,k=K 退化到已知 log N_K 恒等式。首次命中 §10.4 判据，不依赖插值/凹性/单调/Kahn。PROVED。
4. 矩积分表示：log N_K = log c + int_0^1 (E_lambda[e]-e_min)/lambda d lambda，E_lambda[e] 是 mu_K^(lambda) 下边数一阶矩，等价于分量数矩（R1747-C / Gupta 接口）；X2 首次落成精确接口，剩余 GAP 是该矩的显式率。PROVED。
5. s_min(G) >= girth(G)+1 的逐图确定性下界，补上 R2189-A(ii) 审稿硬伤①的下界方向；上界方向仍非严格。PROVED。
6. 三条 no-go：(a) 纯倾斜单项式夹逼最优点恒为 lambda=1，恒等式本身无杠杆；(b) 不交并时 gap 加权可加而 s_min 取各块最小，故 R2189 的"同源"只能尺度级、不能作定量恒等式（审稿硬伤③）；K4 单点粘合 N_K=1,1,5 对照不交并 4^r；(c) R2176-A 的 c_j(f) 偏差符号随 s_min 翻转（s_min=4 时 +0.179，>=6 时 -0.012..-0.019），单标量 f 不足以统一。
7. KILL-GATE：本 lambda 是顶点伪森林集边活度，与 R1721-C 尺寸偏置指数、R1722-B 对数次模倾斜、R1721-B 的 alpha=1 行列式模型不同源；库外检索无先例。但 lambda->0 端仍含 prod_C|C|（R1213-B alpha 门），不得声称绕过 (O3)。

门（五路独立引擎）：research/finiten/r2192_telescope.py（DSU+精确整数枚举，n<=6 全标号图、n=7..9 随机、圈/theta/K_{a,b} 族）给 35780 图、7268323 个 (A,v) 对、924415 层递推、178900 顶层乘积、26127 含电路图，全部零违例；networkx 抽样 1817 对零违例；r2192_lambda_moment.py 给 sympy 6 图无除法多项式零残差、mpmath 50 位最大误差 2.1e-55、不交并 n<=35 内点层（最多 12 个非零系数）4 个 lambda 全过、割点粘合门。JSON：decycling_results/finiten/r2192_telescope.json、r2192_lambda_moment.json。

对抗审稿写入 §11.6：六条硬伤，最重的是"恒等式无杠杆、全部押在 E_lambda[e] 率"与"大 n 门不是 ER 且 K 层 F_K 退化单项式"；升档路径为把 J(B) 写成 Poisson 度加内部边的局部 LDP 鞍点，或证 mu_K^(lambda) 簇展开在 lambda<=1 一致收敛。改进以通过该审查为准。

文档：doc_r2192.py 五步原子更新（1 个 R 块 + §0.0 原位 + §10.5 队首第三十次改写 + §11.6 审稿 + §12.10 统计），备份 logs/随机图去环数.pre_r2192.md；终态 2678 行 / 673173 B / maxR 2192 / distinctR 798 / sha256 e2fb020e...；doc_guard record+check OK；tests/test_hyra_board.py 6 passed。

状态：(L)、(U)、Kahn k=2、P1a 全部未闭合。下一循环主攻：E_lambda[e] 的显式率（cavity 一阶矩 + 簇展开收敛）与 lambda->0 端重数门。
'''

with io.open(P, "a", encoding="utf-8", newline="\n") as fh:
    fh.write(NOTE)
print("appended", P, len(NOTE.encode("utf-8")), "bytes")
