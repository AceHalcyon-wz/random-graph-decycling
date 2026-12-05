# -*- coding: utf-8 -*-
"""Append R2170-A, rewrite §0.0; report deltas."""
import io, shutil, re

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BASE = 556505
s = io.open(P, encoding='utf-8', newline='').read()
l0 = s.count('\n')
shutil.copy2(P, 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-02_pre_R2170.md')

R = r'''
R2170-A（$K_4$ 的 $T_{\rm c}$ 闭式证明；PROVED）：设 $K_4$ 的三终端为 $u,v,w$、第四点为 $x$。$\mathrm{Aut}(K_4)=S_4$ 在三点子集上传递，故 $Z_{uv}=Z_{vw}=Z_{uw}=:a$，$T_{\rm c}=4a^2+a\,Z_1-Z_1Z_5$。三行计数：$a=t+4t^2$（$uv\in F$ 给 $t$ 加 $ux,vx,wx$ 三种 $t^2$；$uv\notin F$ 只余 $u$–$x$–$v$ 路 $t^2$）；$Z_1=1+3t$（空林加三条过 $x$ 的单边，两条以上必连通终端）；$Z_5=3t^2+16t^3$（三条终端二边路加 $16$ 棵生成树）。代入得
$$T_{\rm c}(K_4)=t\,(1+8t+19t^2+16t^3),$$
与 R2169-A 的机检逐项一致，故该闭式由机检升为 PROVED（含终端标号无关性）。

推论：$K_4$ 是 SP 边界外第一个有纸面闭式的核；其系数 $1,8,19,16$ 全正，故 $K_4$ 的四元组与 $T_{\rm c}$ 的正性都不再依赖机检。门：与 R2169-A 的 $24/24$ 多项式恒等（`r2169_factinv.py`）逐项对齐；计数三式在 $t^1..t^4$ 上逐项核验。与旧结论关系：把 R2169-A 的 $K_4$ 条目标为 PROVED；R1250 的多变量负单项仍是多变量侧的障碍，不受影响。（@@DELTA@@）

'''

ANCHOR6 = '\n## 6 严格下界机器\n'
assert s.count(ANCHOR6) == 1
s = s.replace(ANCHOR6, R + ANCHOR6, 1)

NEW00 = '\n'.join([
 '最新 R = R2170-A。主靶：$T_{\\rm c}\\succeq0$ 的唯一剩余义务 CP；$(BL)$ 保持 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)`，残余为"含 $K_4$ minor 且 $t$ 中间值"。',
 '净结论：$K_4$ 的 $T_{\\rm c}=t(1+8t+19t^2+16t^3)$ 已由 $S_4$-传递加三行计数证成（PROVED，含终端无关性），是 SP 边界外首个纸面闭式；五图因子见证（R2169-A）中 $K_4$ 条目随之升级。',
 '已证族（可直接引用）：割点零点与同块因子化（R2128-A/R2150-A/R2166-A）、$2$-和类律（R2131-A）、叶剥离（R2113-A）、终端无关块（R2115-A）、单圈合成（R2125-A）、$\\theta$ 显号分解（R2126-A/R2127-A）、圈族闭式（R2109-A）、VC-3 全线（R1939-A–R1949-A）、SP 全族（Erickson，R2167-A）、$K_4$ 闭式（R2170-A）。',
 '机检边界：CP $42\\,124$ 例、DC $22\\,886$ 例、因子 $2$ 界 $140\\,808$ 值级加 $6\\,876$ 系数级、割点因子化 $120/120$、五图因子 $288$ 例零违例；$T_{\\rm c}$ 系数门 $10\\,504+16\\,610$；真类标号多元门 $64+128$；$Q_3$ 全部 $56$ 三元组 $5\\,577\\,260$ 单项；$\\Delta\\succeq0$ 穷举 $n\\le6$（$514\\,278$ 例）与 $n=7$ $2$-连通 $m\\le9$（$3\\,447\\,780$ 例）。',
 '下一动作：① 菱形的 $4$ 类因子闭式（与 $K_4$ 闭式同法）；② $(U)$ 的 F24 GAP-4 小 $n$ 判定；③ $(L)$ 的计数塌缩（GAP-42 的 profile 律）；④ 含 $K_4$ minor 的 $2$-连通核上 Wagner SOS 形态定号。文档统计见 §12 末。',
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
