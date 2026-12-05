# -*- coding: utf-8 -*-
"""Repair the memory appendix written with shell-unsafe backticks.
Only replaces the freshly appended (corrupted) section, preserving all history.
"""
import io
import os

P = 'd:/Users/15272/Desktop/AI4MATH/.workbuddy/memory/2026-11-04.md'
MARK = '## 追加：R2187 / R2188（用户要求「跳出已载入文档的限制、凭直觉找全新方法论」）'

GOOD = '''## 追加：R2187 / R2188（用户要求「跳出已载入文档的限制、凭直觉找全新方法论」）

- **真正换了对象**：不看自由能/Bethe/插值/Kahn，改看带定向权重的伪森林计数 w(A)=2^{u(A)}·prod_{树分量 C}|C|，W_k=sum_A w(A)，W(z)=sum_k W_k z^k。精确恒等式 log W_k = log N_k + log E_{mu_k}[w]，故 (L) 等价于 log N_K = log W_K - log E_{mu_K}[w] = o(n)。
- **新机制（补偿律）**：W_k 在 2340+22 个图上普遍 log-concave；N_k 在 K_{a,b} 的 4 个层（n=13..16、k=4）失败（R2184-A），4/4 全部由 Delta^2 log E_{mu_k}[w]<0 精确补偿（恒等式二阶差分残差 <=3.6e-15）。这是「高阶项精确相消」的逐图可测实例。
- **no-go 群**：W(z) 与 Q_k=e_k(d)、主子式族、prod(1+z(1+d_v))、det(I+zM)（10 个候选 M）均无恒等式（272 图仅 2 个退化空图匹配）；sympy Sturm 判 W(z) 在 272/272 图全不实根；W(-1)=0 仅 666/1216 图成立（n=3 唯一非零是三角形、值 2）。故 log-concavity 不由 Newton 解释，指向 Lorentzian 但非实根结构。
- **D-367 自我审查**：初稿把 W(z) 误标为「局部因子 CSP 配分函数」。实根性精确判据严格否定 prod_v(1+z alpha_v) 型局部分解（该类必全实负根），故 w(A) 含全局分量耦合——这给 §2.6 的畸变 sigma(c) 一个纯代数解释；真正局部可分解的是 Q(z)=prod_v(1+z d_v)。已就地更正 (i)(iv) 并写 §11.2。
- **R2188 新规范形（不含 Bethe/Kahn）**：令 Q_k=e_k(d)、Qt_k=sum_{A pf} prod_{v in A} d_v，精确分解 (1/n)log N_k = Phi_deg - R1 - R2 - s，其中 R1=(1/n)log(Q/Qt)、R2=(1/n)log(Qt/W)、s=(1/n)log(W/N)；Phi_deg(kappa)=inf_z[E_{Pois(c)} log(1+z d) - kappa log z]（修正 R2187 脚本误用的 sup）。(L) 等价于 Phi_deg(kappa_q)-R1-R2=s(kappa_q)，两侧都是 pf 集上的分量统计量。
- **门与 D-368**：54 个 ER 图精确整数给 R1≈kappa·psi(c·kappa)；rho=R2+kappa·log kappa 在 c=3 为 -0.008、c=4 为 +0.206、c=6 为 +0.291（n=13）且不随 n 消；405 个层点的 kappa·log(c·kappa) 型拟合 R^2<=0.893、pooled 0.795，故 rho 无简单闭式、须走 pf 集度剖面 LDP。D-368 更正初稿把 R2 误释为「出边目标定位率」——两种定向权重计数对象不同，-kappa·log kappa 只是拟合而非推导；恒等式链与 Phi_deg 不变。
- 落盘：R2187-A（含 D-367 补注）、R2188-A（含 D-368 补注与 rho 拟合门）、§0.0 三行、§10.5 队首第二十六次改写、§11.2 两行、§11.6 两段审稿增量。文档终态 2587 行 / 641683 B / maxR 2188 / 794 个 R，doc_guard record/check 通过、回归 6 passed。脚本 research/finiten/r2187*.py 至 r2189*.py 共 12 个、JSON 9 份、日志 12 份、备份 4 份。(L)、(U)、Kahn、P1a 仍 OPEN；两条并行新路线登记在 §10.5。
'''

s = io.open(P, encoding='utf-8', newline='').read()
i = s.find(MARK)
assert i > 0, 'marker not found'
head = s[:i]
out = head + GOOD
io.open(P, 'w', encoding='utf-8', newline='').write(out)
chk = io.open(P, encoding='utf-8', newline='').read()
assert chk == out and '、。精确恒等式' not in chk
print('repaired: bytes', len(chk.encode('utf-8')),
      '| appendix lines', GOOD.count('\n'))
