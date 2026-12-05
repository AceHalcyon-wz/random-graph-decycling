# -*- coding: utf-8 -*-
"""Atomic doc update for R2139 (exact anchors taken from the live file)."""
import io, os, shutil

P = r'd:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
BK = r'd:\Users\15272\Desktop\AI4MATH\logs\backups'
s = io.open(P, encoding='utf-8', newline='').read()
n0 = s.count('\n')
b0 = len(s.encode('utf-8'))
shutil.copy2(P, os.path.join(BK, '随机图去环数_before_R2139.md'))


def rep(a, b, tag, n=1):
    global s
    c = s.count(a)
    assert c == n, (tag, c)
    s = s.replace(a, b)


rep('最新 R = R2138-C。', '最新 R = R2139-B。', 'hdr')

old_q = r'当前队列（2026-11-02 第十七次改写）：① 整路搬移族（把 $u$–$v$ 路整体搬入 $F$、$v$–$w$ 路整体搬入 $G$ 等）的桶级 Hall——先证合法性判据（整路可加 $\iff$ 路上无 $F$-内回路），再验 $Q_3$ 与五图电池外的覆盖（R2138-C 证明宽 $2$ 不足、$Q_3$ 需宽 $3$ 且极值形态恰为整路）；② 非紧桶的槽计数加局部修复（$A-B\ge1$）；③ 若两轮内不闭合，收束为独立性陈述与已证族清单，并把 $T_{\rm c}\succeq0$ 作为独立开问题陈述。'
new_q = r'当前队列（2026-11-02 第十八次改写）：① 跨臂双边搬移族（R2139-B 的形态：一边在 $v$-臂、一边在 $w$-臂）加整臂前缀族，作为桶级 Hall 的完整证书族，并给出合法性判据；② 非紧桶的槽计数加局部修复（$A-B\ge1$）；③ 若两轮内不闭合，收束为独立性陈述与已证族清单，并把 $T_{\rm c}\succeq0$ 作为独立开问题陈述。'
rep(old_q, new_q, 'queue0')

anchor6 = '\n## 6 严格下界机器\n'
block = r'''

R2139-A（整臂搬移引理；PROVED-三行）：设 $F$ 为类 $1$ 森林、$G$ 为含 $v\sim_G w$ 的森林、$m$ 为 $u,v,w$ 在 $G$ 的 Steiner 中位点、$P_{mt}$ 为 $m$–$t$ 臂。(i) 若 $m\ne v$，则任意 $A\subseteq P_{mv}$ 使 $F\cup A$ 无圈时 $G\setminus A$ 的类为 $uw$，故像格 $(\mathrm{cl}F',uw)\in\mathrm{GOOD}$：$F\cup A$ 无圈排除类 $5$，$\mathrm{cl}F'\in\{1,uv,vw,uw\}$，而 $\{1,uv,vw,uw\}\times\{uw\}$ 四格全正。(ii) 若 $m=v$，$A\subseteq P_{vu}$ 使 $F\cup A$ 无圈时 $G\setminus A$ 类为 $vw$，若再有 $\mathrm{cl}F'=uv$ 则像格 $(uv,vw)$ 为正。证明：切 $v$-臂使 $v$ 与 $m$ 断开而 $u,w$ 仍经 $m$ 相连。

R2139-B（“单臂搬移充分”否证与覆盖率；COMPUTATIONALLY_VERIFIED）：$Q_3$ 的 $(1,5)$ 坏对中最小宽度 $\ge2$ 者：三元组 $(0,1,6)$ 有 $1\,982$ 条、$(0,2,4)$ 有 $1\,444$ 条。其中存在“整体落在单臂内”的最小搬移者 $1\,960$（$98.9\%$）与 $1\,437$（$99.5\%$）；恰等于整条 $u$-臂者 $82$ 与 $10$（即 R2138-C 的整路极值）。但各有 $22$ 条与 $7$ 条的最小搬移必须跨两臂：显式 $A=\{(1,3),(2,6)\}$ 的两边分别落在 $v$-臂侧与 $w$-臂侧，像格 $(uv,uw)$。故“单臂搬移族充分”为假，正确证书族须含跨臂双边组合；整臂前缀只是其中一类。脚本 `r2139_arms.py`（research/finiten）。
'''
rep(anchor6, block + '\n## 6 严格下界机器\n', 'append')

rep(r'故宽度不是正确参数，证书族须含整路搬移。',
    r'故宽度不是正确参数，证书族须含整路搬移；R2139-B 进一步否证“单臂搬移充分”（$Q_3$ 有 $22$ 与 $7$ 条最小搬移必须跨两臂）。', 'gap97')

old105 = r'队列（R2138-C 改写）：① 整路搬移族的桶级 Hall（合法性判据 + 覆盖验证，$Q_3$ 需宽 $3$ 且极值为整路）；② 非紧桶用槽计数加局部修复；③ 收束条款不变。'
new105 = r'队列（R2139-B 改写）：① 跨臂双边搬移加整臂前缀族的桶级 Hall（$Q_3$ 的 $22$ 与 $7$ 条反例给出形态）；② 非紧桶用槽计数加局部修复；③ 收束条款不变。'
rep(old105, new105, '105')

n1 = s.count('\n')
s = s.replace('本文统计：约 1991 行', f'本文统计：约 {n1} 行')
io.open(P, 'w', encoding='utf-8', newline='').write(s)
n2 = s.count('\n')
b2 = len(s.encode('utf-8'))
print('lines', n0, '->', n2, 'delta', n2 - n0)
print('bytes', b0, '->', b2, 'delta', b2 - b0)
