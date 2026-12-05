# -*- coding: utf-8 -*-
"""Round: append R2161-A, update §0.0 headline and next action ④."""
import io, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
s = io.open(P, encoding='utf-8', newline='').read()
n0 = len(s.encode('utf-8')); l0 = s.count('\n')
shutil.copy2(P, 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-02_pre_R2161.md')

ANCHOR6 = '\n## 6 严格下界机器\n'
assert s.count(ANCHOR6) == 1
R = r'''
R2161-A（$\theta$ 族五类计数的 $(q,Q,D)$ 双射分解与逐项证书 no-go；PROVED-双射加计算）：设 $\Theta(a,b,c)$ 为 $s$–$t$ 间三条内点不交路径（长 $a,b,c$），终端 $u,v,w$ 各距 $s$ 一条短边，$L_1=a-1$ 等。任一森林由三部分唯一确定：(i) $x\in\{0,1\}^3$ 记录三条短边是否在 $F$；(ii) $S\subseteq\{1,2,3\}$ 记录三条长段是否整段在 $F$；(iii) 每条 $i\notin S$ 的长段的真子集。权为 $q^{\vert x\vert}\prod_{i\in S}Q_i\prod_{i\notin S}D_i$，其中 $Q_i=q^{L_i}$、$D_i=(1+q)^{L_i}-Q_i$，两者在 $t$ 上系数非负。无圈条件为 $x_ux_vS_1S_2$、$x_ux_wS_1S_3$、$x_vx_wS_2S_3$ 三个乘积全为 $0$；五类由收缩图（顶点 $s,t,u,v,w$；$su,sv,sw$ 按 $x$，$ut,vt,wt$ 按 $S$）的连通性决定。故五类计数是 $64$ 项显式和，$q,Q,D$ 的系数全 $+1$。门：$(a,b,c)=(2,2,2),(2,2,3),(2,3,4),(3,3,3),(3,4,5)$ 与暴力枚举逐系数相等（$5/5$，`r2161_theta_cert.py`、`r2155_theta.py`）。
no-go（COMPUTATIONALLY_VERIFIED）：$T_{\rm c}=ab+ac+bc+c^2+cn-ne$ 在该基下不逐项非负——$147$ 个单项中 $72$ 个负（$q$-次数 $0$–$6$、$D$-次数 $0$–$6$，最负 $-33$）；换基 $D_i=R_i-Q_i$ 或 $Q_i=R_i-D_i$（$R_i=(1+q)^{L_i}$）仍有 $43$ 与 $65$ 个负单项。故 $\theta$ 的正性不能在该细分基上逐项证书化，负项与单坏格 $(1,5)$ 的 $ne$ 原子对同源。诚实项：只覆盖 $\alpha=\beta=\gamma=1$ 的终端位置，一般位置需六参数版本。与旧结论关系：R2126-A/R2127-A 的固定参数分解是本条特例；$(BL)$ 的 $\theta$ 闭环（R1992-A）是不同对象、不受影响。（Δ行 $+7$，ΔB $+2\,600$）

'''
s = s.replace(ANCHOR6, R + ANCHOR6, 1)

old = '最新 R = R2159-A。'
assert s.count(old) == 1
s = s.replace(old, '最新 R = R2161-A。', 1)

old2 = '；④ $\\theta$ 族 $T_{\\rm c}$ 的逐段枚举（三路径基例，$\\alpha=\\beta=\\gamma=1$ 已机检零负，待一般 $a,b,c$）。'
assert s.count(old2) == 1
new2 = ('；④ $\\theta$ 族 $T_{\\rm c}$：$\\alpha=\\beta=\\gamma=1$ 已有 $(q,Q,D)$ 双射分解'
        '（R2161-A），但逐项证书在 $147$ 项中失败 $72$，故需注入或新基。')
s = s.replace(old2, new2, 1)

assert '\r' not in s and '\t' not in s
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
n1 = len(s.encode('utf-8')); l1 = s.count('\n')
print('bytes %+d lines %+d pipes %d dollars_even %s' % (n1 - n0, l1 - l0, s.count('|'), s.count('$') % 2 == 0))
