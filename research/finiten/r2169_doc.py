# -*- coding: utf-8 -*-
"""Append R2169-A, rewrite §0.0; report deltas."""
import io, shutil, re

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BASE = 554509
s = io.open(P, encoding='utf-8', newline='').read()
l0 = s.count('\n')
shutil.copy2(P, 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-02_pre_R2169.md')

R = r'''
R2169-A（SP 边界上的显式因子清单与 $K_4$ 闭式；COMPUTATIONALLY_VERIFIED 加恒等式）：对五个图逐有序三元组做精确因式分解，得乘积型正性见证。

$K_4$：$T_{\rm c}=t\,(1+8t+19t^2+16t^3)$ 对全部 $24$ 个有序三元组相同（$S_4$ 三重传递），故 $T_{\rm c}$ 与终端选取无关，是显式闭式。菱形（$K_4-e$，SP）：$4$ 类，计数 $8/8/4/4$，分别为 $t(1+t)(1+2t)^2$、$t(1+8t+19t^2+16t^3)$、$t(1+3t)(1+3t+3t^2)$、$t^2(1+t)^2$。$K_4$ 加一边细分（$n=5$，含 $K_4$ minor）：$11$ 类，字母表含 $t,1+t,1+2t,1+3t,1+4t,1+2t+2t^2,1+3t+3t^2,1+5t+8t^2$ 及全正系数的不可约三次/五次式（$1+8t+19t^2+16t^3$、$1+12t+62t^2+166t^3+235t^4+144t^5$ 等）。$K_{3,3}$：$3$ 类（计数 $72/36/12$）；$W_4$：$6$ 类（计数 $16/16/8/8/8/4$）。

结构读法：全部 $288$ 个三元组的因子系数均非负，故这五图的 $T_{\rm c}\succeq0$ 有完整乘积型见证（强于机检）；且不可约三次式 $1+8t+19t^2+16t^3$ 同时出现在 $K_4$、菱形与 $K_4$-细分族中，是"越过 SP 边界"的原子块——SP 侧因子都被 $t$、$1+t$、$1+kt$、$1+kt+kt^2$ 型闭式覆盖（与 R2109-A/R2126-A/R2127-A 的字母表一致），非 SP 侧首次出现该三次式。升档口：若能把该三次式（或其在 $t$ 下的等价物）写成非平凡正项分解且保持图论意义，即得 $K_4$ 型核的证书，这是 $(BL)$ 在 $K_4$ minor 区的第一块。

门：$24+24+60+120+60=288$ 个有序三元组的精确因式分解（`research/finiten/r2169_factinv.py`，日志 `logs/r2169_factinv.log`），负系数 $0$；$K_4$ 的 $24/24$ 同一多项式。与旧结论关系：把 R2129-A/R2135-A 的机检读数升级为显式因子见证（五图），并把 SP 闭包（R2167-A）与非 SP 侧的边界定位到单一不可约三次式。（@@DELTA@@）

'''

ANCHOR6 = '\n## 6 严格下界机器\n'
assert s.count(ANCHOR6) == 1
s = s.replace(ANCHOR6, R + ANCHOR6, 1)

NEW00 = '\n'.join([
 '最新 R = R2169-A。主靶：$T_{\\rm c}\\succeq0$ 的唯一剩余义务 CP；$(BL)$ 保持 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)`，残余为"含 $K_4$ minor 且 $t$ 中间值"。',
 '净结论：五图（$K_4$、菱形、$K_4$-细分、$K_{3,3}$、$W_4$）的 $T_{\\rm c}$ 全部因子化且因子系数非负（$288$ 三元组），$K_4$ 有闭式 $t(1+8t+19t^2+16t^3)$；非 SP 侧首次出现不可约三次式 $1+8t+19t^2+16t^3$，是越过 SP 边界的原子块。',
 '已证族（可直接引用）：割点零点与同块因子化（R2128-A/R2150-A/R2166-A）、$2$-和类律（R2131-A）、叶剥离（R2113-A）、终端无关块（R2115-A）、单圈合成（R2125-A）、$\\theta$ 显号分解（R2126-A/R2127-A）、圈族闭式（R2109-A）、VC-3 全线（R1939-A–R1949-A）、SP 全族（Erickson，R2167-A）、五图乘积见证（R2169-A）。',
 '机检边界：CP $42\\,124$ 例、DC $22\\,886$ 例、因子 $2$ 界 $140\\,808$ 值级加 $6\\,876$ 系数级、割点因子化 $120/120$、五图因子 $288$ 例零违例；$T_{\\rm c}$ 系数门 $10\\,504+16\\,610$；真类标号多元门 $64+128$；$Q_3$ 全部 $56$ 三元组 $5\\,577\\,260$ 单项；$\\Delta\\succeq0$ 穷举 $n\\le6$（$514\\,278$ 例）与 $n=7$ $2$-连通 $m\\le9$（$3\\,447\\,780$ 例）。',
 '下一动作：① 对 $1+8t+19t^2+16t^3$ 做非平凡正项分解并保持图论意义（$K_4$ 核证书）；② $(U)$ 的 F24 GAP-4 小 $n$ 判定；③ $(L)$ 的计数塌缩（GAP-42 的 profile 律）；④ 含 $K_4$ minor 的 $2$-连通核上 Wagner SOS 形态定号。文档统计见 §12 末。',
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
