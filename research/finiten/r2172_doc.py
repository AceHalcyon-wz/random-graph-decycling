# -*- coding: utf-8 -*-
"""Append R2172-A, rewrite §0.0; report deltas."""
import io, shutil, re

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BASE = 558799
s = io.open(P, encoding='utf-8', newline='').read()
l0 = s.count('\n')
shutil.copy2(P, 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-02_pre_R2172.md')

R = r'''
R2172-A（菱形的四轨道闭式与树耳律的中介条件；COMPUTATIONALLY_VERIFIED 加精确判据）：菱形（$K_4$ 去边 $23$，沿界面边 $01$ 分成两三角形）。四轨道按 $\{u,w\}$ 与界面边的关系分类，$T_{\rm c}$ 为 $t(1+t)(1+2t)^2$（$8$ 例：$v\in\{0,1\}$ 且三终端在同一三角形）、$t(1+3t)(1+3t+3t^2)$（$4$ 例：$v$ 为所在三角形第三顶点、$\{u,w\}=\{0,1\}$）、$t^2(1+t)^2$（$4$ 例：$\{u,w\}=\{2,3\}$ 型）、$t(1+8t+19t^2+16t^3)$（$8$ 例：终端跨两三角形且 $\{u,w\}\notin\{\{0,1\},\{2,3\}\}$ 的跨侧型）。四者与 R2169-A 的 $8/4/4/8$ 计数逐项对齐，且全部因子系数非负。

中介判据（把 E-20 精确化到本分解）：把 R2131-A 的树耳律直接用于本 2-和分解（界面 $x,y=0,1$、耳为 $3$ 或无终端路径）时，预测 $(1+2t)^2T_{\rm c}(\triangle)$ 仅当 $\{u,w\}\ne\{x,y\}$ 时成立（上表 $8$ 例匹配）；当 $\{u,w\}=\{x,y\}$（即 $c$-对恰为界面对，$v$ 为所在三角形的第三顶点）时耳可经 $x,y$ 把 $u,w$ 并入同一分量，类被改变，四例全部失配（实测值 $t(1+3t)(1+3t+3t^2)$ 对预测 $t(1+t)(1+2t)^2$）。故 2-和律的可直接使用域须加条件"$c$-对 $\ne$ 界面对"；R2131-A 的已核域（$C_4$ 的 $24/24$）与本条不矛盾，但条文若不加此条件不可直接外推。

门：菱形全部的 $24$ 个有序三元组，四型计数 $8/4/4/8$ 与四条闭式逐项相等（`research/finiten/r2172_diamond.py`）；树耳预测的匹配 $8/12$ 与失配 $4/12$ 逐例记录。与旧结论关系：给出菱形（SP 边界外最小核之一）的完整四型闭式，并把 E-20 的"可中介"失败精确为"$c$-对 $=$ 界面对"。（@@DELTA@@）

'''

ANCHOR6 = '\n## 6 严格下界机器\n'
assert s.count(ANCHOR6) == 1
s = s.replace(ANCHOR6, R + ANCHOR6, 1)

NEW00 = '\n'.join([
 '最新 R = R2172-A。主靶：$T_{\\rm c}\\succeq0$ 的唯一剩余义务 CP；$(BL)$ 保持 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)`，残余为"含 $K_4$ minor 且 $t$ 中间值"。',
 '净结论：菱形四轨道闭式齐备（$t(1+t)(1+2t)^2$、$t(1+3t)(1+3t+3t^2)$、$t^2(1+t)^2$、$t(1+8t+19t^2+16t^3)$，计数 $8/4/4/8$，均非负）；2-和树耳律的直接使用域须加"$c$-对 $\\ne$ 界面对"（E-20 精确化；失配 $4/12$ 逐例）。',
 '已证族（可直接引用）：割点零点与同块因子化（R2128-A/R2150-A/R2166-A）、$2$-和类律（R2131-A，需 $c$-对条件）、叶剥离（R2113-A）、终端无关块（R2115-A）、单圈合成（R2125-A）、$\\theta$ 显号分解（R2126-A/R2127-A）、圈族闭式（R2109-A）、VC-3 全线（R1939-A–R1949-A）、SP 全族（Erickson，R2167-A）、$K_4$ 闭式（R2170-A）、菱形四型（R2172-A）。',
 '机检边界：CP $42\\,124$ 例、DC $22\\,886$ 例、因子 $2$ 界 $140\\,808$ 值级加 $6\\,876$ 系数级、割点因子化 $120/120$、五图因子 $288$ 例、轨道门五图、菱形四型 $24$ 例零违例；$T_{\\rm c}$ 系数门 $10\\,504+16\\,610$；$Q_3$ 全部 $56$ 三元组 $5\\,577\\,260$ 单项；$\\Delta\\succeq0$ 穷举 $n\\le6$（$514\\,278$ 例）与 $n=7$ $2$-连通 $m\\le9$（$3\\,447\\,780$ 例）。',
 '下一动作：① $(U)$ 的 F24 GAP-4 小 $n$ 判定；② $(L)$ 的计数塌缩（GAP-42 的 profile 律）；③ 含 $K_4$ minor 的 $2$-连通核上 Wagner SOS 形态定号；④ $c$-对条件的纸面证明（2-和律的加条件版）。文档统计见 §12 末。',
])
i0 = s.find('最新 R = ')
assert s.count('最新 R = ') == 1
j0 = s.find('下一动作：', i0)
assert s.count('下一动作：') == 1
assert 0 < j0 - i0 < 6000
j1 = s.find('\n', j0)
s = s[:i0] + NEW00 + s[j1:]

assert '\r' not in s and '\t' not in s
s = s.replace('@@DELTA@@', 'TMPDELTA')
for _ in range(4):
    n1 = len(s.encode('utf-8'))
    dl0 = s.count('\n') - l0
    if 'TMPDELTA' in s:
        s = s.replace('TMPDELTA', 'Δ行 $+%d$，ΔB $+%d$' % (dl0, n1 - BASE))
    else:
        s = re.sub(r'Δ行 \$[+]\d+\$，ΔB \$[+]\\,?\d+\$', 'Δ行 $+%d$，ΔB $+%d$' % (dl0, n1 - BASE), s, count=1)
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
n2 = len(s.encode('utf-8'))
print('bytes %+d (final %d) lines %+d pipes %d dollars_even %s' % (
    n2 - BASE, n2, s.count('\n') - l0, s.count('|'), s.count('$') % 2 == 0))
