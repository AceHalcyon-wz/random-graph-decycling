# -*- coding: utf-8 -*-
import io
P = 'd:/Users/15272/Desktop/AI4MATH/.workbuddy/memory/2026-11-05.md'
TXT = '''

## R2191 弧：前所未有的算法 Zero-Counting Squeeze / Phase-Cancelled Replica

- 用户信号「令人绝望，我们需要一个前所未有的算法」→ 换到此前项目从未用过的工具：整函数零点、Jensen 围道公式、Parseval 等大小双副本、幂平均层级、辐角原理、带相位 replica trick。KILL-GATE 检查：文档无 Jensen/围道/零点计数/圆法用于去环数的先例（只有 Cauchy 系数估计与概率论 Jensen 不等式）。
- **定理 A（PROVED）**：Z_G(z)=sum_{A pf} z^{|A|}=sum_{k<=K} N_k z^k，N_0=1，首项系数就是 N_K=N_{k_max}。零点 zeta_j 给 N_K=prod(-zeta_j)^{-1}，故 (L) 等价于零点模的几何平均趋于 1。14 个精确图误差 <=4.97e-15。
- **定理 B/C（PROVED）**：I(R)=(1/2pi)int log|Z_G(R e^{i th})| = K log R + log N_K + O(R)，O(R)=sum_{|zeta|>R}log(|zeta|/R)>=0，R>=Cauchy 界 1+max N_k/N_K 时 O=0。Holder + Parseval (1/2pi)int|Z|^2 = sum_k N_k^2 R^{2k} 给 ZCS 不等式 log N_K <= (1/2)log(sum N_k^2 R^{2k}) - K log R - O(R)。Jensen 残差 <=3.55e-15，ZCS 14/14 成立，比经典 log Z(R)-K log R 紧（n=4：1.008 对 1.622）。
- **算法 ZCS**（可执行）：输入精确整数 N_k，D_G(R)=sum N_k^2 R^{2k}（等大小双副本计数），Markov 给 P[N_K>=e^{eps n}] <= e^{-2eps n} R^{-2K} E[D_G(R)]；若 limsup (1/n)log E[D_G(e^{beta*})] <= 2 beta* kappa_q 则 (L) 成立，不经插值/空腔/Kahn。E[D_G] 在 n=3,4,5 由全部标号图 Fraction 精确枚举。
- **矩层级 + 辐角（PROVED + 门）**：幂平均 M_q 随 q 递增，故 q->0 收敛到精确 Jensen 值；29 组精确系数高精度数值中 q=0.25 全部最紧（修正初稿误判 L^2 最紧）。辐角原理 (1/2pi)Delta arg Z = 圆内零点数，29/29 与精确零点计数一致。留数/辐角首次进入本课题。
- **PCR（CONJECTURAL）**：q->0 淬火版 E[int|Z|^q] 是带相位相消的 replica trick；全部 n<=5 标号图精确枚举给 Delta_n=(1/n)(log E int|Z|^q - log E Z^q) in [-0.255,-0.104]，12/12 负，n=3,4,5 均值 -0.207/-0.162/-0.147（缓降，趋势未定），不足以抵消退火 gap A(kappa_q)=0.264。
- **对抗裁决（审稿要求的「证或判死」，已执行）**：n=3..6、c=2/3/4 全部标号图精确 Fraction 枚举，max_k (1/n)log E[N_k^2]/(E N_k)^2 对 c=3 为 0/0.191/0.214/0.224（趋于约 0.22>0），故 ZCS 的退火 Markov 条件判死——等大小约束不限制重叠 s=|A cap A'|，重叠谱翼仍在，命中 KILL LIST 的「未条件化二阶矩」。简单归一化 N_k/binom(n,k) 不改变该比值（精确验证），换被计数变量须做重叠条件化。PCR 增益不足以抵消 0.22 的翼。
- **净结论收缩**：定理 A/B/C、零点表征、幂平均层级、辐角原理保留为 PROVED 新工具；算法 ZCS 的退火执行版判 FALSE；$(L)$、$(U)$、P1a 未闭合。改进以通过裁决为准，不以数值吻合为准。
- 落盘：R2191-A（含就地裁决补注）+ §0.0 三行 + §10.5 队首第二十九次改写（新增 ⑨ 裁决路线）+ §11.6 审稿增量与裁决追加 + §12.10 统计。文档终态 2653 行 / 663969 B / maxR 2191 / 797 个 R，doc_guard record/check 通过、回归 6 passed。脚本 research/finiten/r2201_zcs.py、r2202_zcs2.py、r2203_moment.py、r2204_pcr.py、r2205_verdict.py、doc_r2191.py、fix_r2191_verdict.py；JSON 与日志同名。注：一次内联 python -c 的双引号 shell 反引号替换损坏了 §11.6 裁决段，已用 fix_r2191_verdict.py 修复并复核（教训：含反引号的文本一律走 .py 文件，禁内联 shell）。
'''
with io.open(P, 'a', encoding='utf-8', newline='') as f:
    f.write(TXT)
print('appended', len(TXT), 'chars')
