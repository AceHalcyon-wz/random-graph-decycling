# -*- coding: utf-8 -*-
"""R2433-A：P1a 的单一核心归约 + 税-free 载体判据 + 可能性空间有限化"""
import io
import os
import re
import shutil

DOC = '随机图去环数.md'
BAK = os.path.join('logs', 'backups', '随机图去环数_20261121_pre-R2433.md')
old = io.open(DOC, encoding='utf-8', newline='').read()
n0, b0 = old.count('\n') + 1, len(old.encode('utf-8'))
if not os.path.exists(BAK):
    shutil.copy2(DOC, BAK)
assert io.open(BAK, encoding='utf-8', newline='').read() == old
s = old

R = r'''[R2433-A]
object=P1a 的单一核心归约、税-free 载体判据与可能性空间的有限化
exact=(i) 归约（PROVED-等价）：因 $\ge$ 半边无条件（KK 包络与 $Z\ge\lambda^{k_{\max}}$），P1a 的全部内容就是单条不等式 $F(e^{\beta^*})\le F_B(\beta^*)$，等价 $gap:=\lim_n\frac1n\log N_{k_{\max}}=0$，等价 $(L)$；$gap$ 与 $F(e^{\beta^*})-F_B(\beta^*)$ 逐字相等（自由能缺口恒等式），故 $(U)$ 只是同一数的上侧读数、无第三障碍。已证 $\ell(c)\le\liminf\varphi/n\le\limsup\varphi/n\le u(c)$，两端的改进恰好是 $gap$；输入仍需接触 $k_{\max}=\kappa_qn+\Theta(1)$（机检 $n\le66$，非定理）。
exact=(ii) 载体判据（PROVED，两行）：设 $\mathcal A_K=\{A:G[A]\ \text{pf},\ \vert A\vert=K\}$。若权 $w:\mathcal A_K\to(0,\infty)$ 满足 (a) $\inf_{\mathcal A_K}w\ge e^{-o(n)}$、(b) $\sum_{\mathcal A_K}w=e^{o(n)}$，则 $N_K=e^{o(n)}$。证 $N_Ke^{-o(n)}\le\sum w\le e^{o(n)}$。故 $(L)$ 可由任一低税载体交付，不必正面计数。
exact=(iii) 两个自然载体的判定（PROVED-no-go）：$w\equiv1$ 满足 (a)，而 (b) 恰是 $(L)$（空洞）；$w=M(A)=2^{u(A)}\prod_C\vert C\vert$ 满足 (a)，但最大伪森林有 $\Theta(n)$ 个 $\ge2$ 的分量使 $\prod_C\vert C\vert$ 可达 $e^{\Theta(n)}$，(b) 假，且 $\sum_{\mathcal A_K}M$ 无行列式表示（R2187-A D-367）。故唯一可能有效的载体必须同时"行列式可算"与"逐点低税"，即税-free 载体问题。
exact=(iv) 四个确定号来源的税（PROVED 汇总）：Cauchy–Binet/Lagrange（$pq-x^2=\tau b$、$\tau^2u_e(f)^2$）只到顶壳，第二壳起付尺寸偏置（R1753-B）；矩阵—森林定理只给有根侧，付根化税 $\sigma_\infty\le\log\frac43$（R2391-A/R2392-A）；Markov–Lukács／Bernstein 给 $Q\ge0$ 于 $[0,1]$ 但不给 $Q(1)$ 的界（R2190-A、R2432-A）；Möbius／Abel 给精确恒等式而尾巴未知（R2410-A）。四税各为 $\Theta(1)$，可加性未证（R2369-A(iii)），禁相乘或互代。
exact=(v) 可能性空间（有限化）：Q1 载体判据 (ii) 的正面实例——行列式可算且逐点 $e^{-o(n)}$ 的权，含 $\prod_\ell(1-u_\ell)$ 的逐根 Gram／判别式表示（R2432-A(v)）；Q2 $\delta_{\rm H}=o(n/\log n)$ 的刚性（R2240-A 判据；$n_c\le66$ 实测 $\delta_{\rm H}\le9$）；Q3 $\Pr_p[\mathrm{pf}]$ 的率，即 GAP-11 的 $\mathcal U_n$ 饱和；Q4 F24 的两个硬点（GAP-4 的 $n\le12$ 有限检查与 GAP-2 的算子选择）；Q5 $\mathcal K$ 的交叉引理（系数级受公开猜想阻断，值级仍开）。Q1、Q2 各自单独推出 $(L)$ 且互不依赖；Q3 与 Q1 是同一对象的两种读法。
exact=(vi) 核心问题（可判定陈述）：是否存在行列式或 Gram 可算的权 $w$ 于 $\mathcal A_K$ 上使 $\inf w\ge e^{-o(n)}$ 且 $\sum w=e^{o(n)}$；等价地，$\prod_\ell(1-u_\ell)$ 是否有逐根显式位移表示（$\sum_\ell u_\ell^r=-E_0$ 于 $1\le r<s_{\min}$，$s_{\min}=(1+o(1))\log_c n$）。否定答案会把全部行列式载体整族排除，只剩 Q2／Q3 两条概率—结构路线。
exact=(vii) 适用与残余：(i) 是等价链的收紧（$\ge$ 半边免费）；(iii)(iv) 是 no-go 而非不可能定理；(v) 的排序只按可判性，不按历史投入；$(L)$、$(U)$、P1a 均未证。
status=PROVED;GAP
source=R2432-A;R2182-A;R2240-A;R2187-A;R2391-A;R1753-B;R2410-A;R2190-A
'''
anchor = '\n[S2.5] 2.5 三枚障碍与同源核\n'
assert s.count(anchor) == 1
s = s.replace(anchor, '\n' + R + anchor.lstrip('\n'))

old_s0 = r'''exact=最新 R = R2432-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 CONDITIONAL。
exact=主靶：$(L)$ 的根位移证书（$\prod_\ell(1-u_\ell)$ 的 Gram／判别式表示，R2432-A(vi)）；GAP-100 已闭（$s_{\min}=(1+o(1))\log_c n$ whp）；并行 P1b-side 极限存在性靶 GAP-99 与 $\mathcal K$ 侧交叉引理。'''
new_s0 = r'''exact=最新 R = R2433-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 CONDITIONAL。
exact=主靶：$gap=0$ 的税-free 载体（R2433-A(vi)），两条互不依赖入口为根位移证书与 $\delta_{\rm H}=o(n/\log n)$；GAP-100 已闭（$s_{\min}=(1+o(1))\log_c n$ whp）。'''
assert s.count(old_s0) == 1
s = s.replace(old_s0, new_s0)

old_q = r'''exact=队首（R2431-A 后）：① 用四族路装配把 R2307-A 私有见证注入的像计数化，攻 $\delta_{\rm H}\le C$（R2240-A 判据）；② 给 $\Pr_{p=\lambda/(1+\lambda)}[G[A]\ \mathrm{pf}]$ 在 ER 上的率，闭合 $\mathcal U_n$ 饱和；③ 构造 GAP-99 的顶点数插值耦合；④ 给 $\sum_{j>s_{\min}}h_j$ 的图依赖内点显号证书，并在 R2428-A(vii) 松弛族上验证不成立；⑤ 把 $[w^j]\hat Q/Q$ 写成 $\tau_k-N_k$ 的有限显号和接 $\sigma_B(\beta)$。'''
new_q = r'''exact=队首（R2433-A 后）：① Q1——在 $n\le30$ 精确谱上定标近 1 根位移 $\vert\epsilon_\ell\vert$ 的分布，判"整体位移 $\Theta(1)$"是否成立，并据此给 $\prod_\ell(1-u_\ell)$ 的逐根 Gram／判别式表示或形式化 no-go；② Q2——用四族路装配把 R2307-A 私有见证注入的像计数化，攻 $\delta_{\rm H}=o(n/\log n)$；③ Q3——给 $\Pr_{p=\lambda/(1+\lambda)}[G[A]\ \mathrm{pf}]$ 在 ER 上的率；④ Q4——F24 的 GAP-4（$n\le12$ 有限检查）与 GAP-2（算子选择）；⑤ Q5——交叉引理 $Cross(U,e)\succeq0$ 的值级形态。'''
assert s.count(old_q) == 1
s = s.replace(old_q, new_q)

src = '\nsource=R2432-A;R2182-A;R2240-A;R2187-A;R2391-A;R1753-B;R2410-A;R2190-A\n'
assert s.count(src) == 1
n1, b1 = s.count('\n') + 1, len(s.encode('utf-8'))
s = s.replace(src, src + r'exact=$(\Delta\text{行},\Delta B)=(+%d,+%d)$' % (n1 - n0, b1 - b0) + '\n')
n1, b1 = s.count('\n') + 1, len(s.encode('utf-8'))
assert s.count('|') == 0 and '\t' not in s and '\r' not in s
tmp = DOC + '.tmp'
with io.open(tmp, 'w', encoding='utf-8', newline='\n') as f:
    f.write(s)
os.replace(tmp, DOC)
print('delta lines', n1 - n0, 'bytes', b1 - b0)
a = s.index('[R2433-A]')
b = s.index('[S2.5] 2.5 三枚')
blk = s[a:b].split('\n')
print('block lines', len(blk), 'odd-dollar', [(k, l.count('$')) for k, l in enumerate(blk) if l.count('$') % 2])
print('R2433 once', s.count('[R2433-A]'), 'latest ok', '最新 R = R2433-A' in s)
