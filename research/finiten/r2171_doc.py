# -*- coding: utf-8 -*-
"""Append R2171-A, rewrite §0.0; report deltas."""
import io, shutil, re

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BASE = 557540
s = io.open(P, encoding='utf-8', newline='').read()
l0 = s.count('\n')
shutil.copy2(P, 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-02_pre_R2171.md')

R = r'''
R2171-A（$T_{\rm c}$ 的轨道不变性与型数完全性；PROVED 加 COMPUTATIONALLY_VERIFIED）：(i) 对任意 $\sigma\in\mathrm{Aut}(G)$，$T_{\rm c}(\sigma u,\sigma v,\sigma w)=T_{\rm c}(u,v,w)$（$T_{\rm c}$ 只依赖三终端间的连通关系）；又 $u\leftrightarrow w$ 下不变（$a\leftrightarrow b$ 对称）。故 $T_{\rm c}$ 在群 $\langle\mathrm{Aut}(G),(u\,w)\rangle$ 的轨道上恒定：型数 $\le$ 轨道数，且每轨道只需算一次。(ii) 五图上型数 $=$ 轨道数：$K_4$ $1/1$、菱形 $4/4$、$K_4$-细分 $11/11$、$K_{3,3}$ $3/3$、$W_4$ $6/6$；故轨道是这五图上 $T_{\rm c}$ 的完全不变量，且 R2169-A 的型计数（菱形 $8/8/4/4$、$K_{3,3}$ $72/36/12$、$W_4$ $16/16/8/8/8/4$）正是轨道大小分布。

门：穷举全部 $|\mathrm{Aut}|\le72$ 的置换与 $24+24+60+120+60$ 个有序三元组上的精确 $T_{\rm c}$ 多项式（`research/finiten/r2171_orbits.py`，日志 `logs/r2171_orbits.log`），五图逐项 $MATCH$。与旧结论关系：把 R2169-A 的型计数升级为轨道级陈述并提供"按轨道只算一次"的约简；$T_{\rm c}$ 的状态与缺口不变。（@@DELTA@@）

'''

ANCHOR6 = '\n## 6 严格下界机器\n'
assert s.count(ANCHOR6) == 1
s = s.replace(ANCHOR6, R + ANCHOR6, 1)

NEW00 = '\n'.join([
 '最新 R = R2171-A。主靶：$T_{\\rm c}\\succeq0$ 的唯一剩余义务 CP；$(BL)$ 保持 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)`，残余为"含 $K_4$ minor 且 $t$ 中间值"。',
 '净结论：$T_{\\rm c}$ 在 $\\langle\\mathrm{Aut}(G),(u\\,w)\\rangle$ 轨道上恒定且五图上轨道为完全不变量（$1/4/11/3/6$ 与型数全等），故族证书可按轨道组织（每轨道仅一次）；SP 侧由 Erickson 闭包、$K_4$ 有纸面闭式（R2170-A）。',
 '已证族（可直接引用）：割点零点与同块因子化（R2128-A/R2150-A/R2166-A）、$2$-和类律（R2131-A）、叶剥离（R2113-A）、终端无关块（R2115-A）、单圈合成（R2125-A）、$\\theta$ 显号分解（R2126-A/R2127-A）、圈族闭式（R2109-A）、VC-3 全线（R1939-A–R1949-A）、SP 全族（Erickson，R2167-A）、$K_4$ 闭式（R2170-A）。',
 '机检边界：CP $42\\,124$ 例、DC $22\\,886$ 例、因子 $2$ 界 $140\\,808$ 值级加 $6\\,876$ 系数级、割点因子化 $120/120$、五图因子 $288$ 例、轨道门五图零违例；$T_{\\rm c}$ 系数门 $10\\,504+16\\,610$；真类标号多元门 $64+128$；$Q_3$ 全部 $56$ 三元组 $5\\,577\\,260$ 单项；$\\Delta\\succeq0$ 穷举 $n\\le6$（$514\\,278$ 例）与 $n=7$ $2$-连通 $m\\le9$（$3\\,447\\,780$ 例）。',
 '下一动作：① 菱形四轨道的逐轨道纸面计数（与 R2170-A 同法）；② $(U)$ 的 F24 GAP-4 小 $n$ 判定；③ $(L)$ 的计数塌缩（GAP-42 的 profile 律）；④ 含 $K_4$ minor 的 $2$-连通核上 Wagner SOS 形态定号。文档统计见 §12 末。',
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
