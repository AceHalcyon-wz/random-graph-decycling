# -*- coding: utf-8 -*-
"""Round update 2: append R2158-A, patch §0.0 headline."""
import io
import shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BK = 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-02_pre_R2158.md'

s = io.open(P, encoding='utf-8', newline='').read()
n0 = len(s.encode('utf-8'))
l0 = s.count('\n')
shutil.copy2(P, BK)

ANCHOR6 = '\n## 6 严格下界机器\n'
assert s.count(ANCHOR6) == 1
R = '''
R2158-A（A/B 坐标的转置–恒等分解与桶级 Hall 负结果；PROVED 恒等式加计算 no-go）：沿用 R2137-B 的 A/B 记账（$A=\\{(F,G):u\\nsim_F v,\\ v\\nsim_G w\\}$、$B=\\{(F,G):F\\ \\text{类}\\ 1\\}$，逐桶 $\\mu$ 的系数为 $|A|-|B|$）。按 $G$ 的类把 $B$ 分成 $B_1$（$G\\in\\{1,uv,uw\\}$）、$B_2$（$G$ 类 $vw$）、$B_3$（$G$ 类 $5$）。转置 $\\tau(F,G)=(G,F)$ 是 $B_2\\to A_2\\subseteq A$ 的双射（$G$ 类 $vw$ 给 $u\\nsim v$、$F$ 类 $1$ 给 $v\\nsim w$），恒等把 $B_1$ 放进 $A$，且 $A_2\\cap B_1=\\varnothing$。于是逐桶
$$[x^\\mu]\\Delta=|A\\setminus(A_2\\cup B_1)|-|B_3|,\\qquad A_2:=\\tau(B_2).$$
证明两行：$|A|=|A_2|+|B_1|+|A\\setminus(A_2\\cup B_1)|$、$|B|=|B_1|+|B_2|+|B_3|$。门：六图 $237/722/2\\,179/3\\,001/12\\,173/11\\,318$ 桶逐桶零失配。负结果：$B_3$ 只占 $|B|$ 的 $23\\%$–$46\\%$，但 A/B 的剩余槽与五格正集逐桶等量（两者都等于 $|B_3|$ 加系数），而桶级 Hall 在宽 $2$ 下失败 $C_5\\,1$、$C_6\\,5$、$C_7\\,16$、$W_4\\,7$、$K_{3,3}\\,42$、三棱柱 $85$ 桶；五格族在五图电池宽 $2$ 全过（R2136-C）。故 A/B 坐标不是改进方向，“目标集更大”不能替代注入。臂前缀级联（$v$-臂／$w$-臂／$m=v$ 的 $u$-臂，止于首个终端合并）覆盖 $97.6\\%$–$98.6\\%$ 的坏对，桶内碰撞 $1/52/35$（$W_4/K_{3,3}$／三棱柱），残余为 $F=\\varnothing$、$G$ 为三星的桶，其唯一好像需跨臂双边搬移（R2139-B）。与旧结论关系：把 R2137-B 的槽集读法精确化为三项分解；A/B 路线归档为负向，五格族仍为唯一闭合证书形态。脚本 `research/finiten/r2153_hybrid.py`、`r2156_cascade.py`、`r2158_ab_hall.py`。（Δ行 $+8$，ΔB $+3\\,087$）

'''
s = s.replace(ANCHOR6, R + ANCHOR6, 1)

OLD = '最新 R = R2157-A。'
assert s.count(OLD) == 1
s = s.replace(OLD, '最新 R = R2158-A。', 1)

OLD2 = '（D-362）。\n'
assert s.count(OLD2) >= 1
s = s.replace(OLD2, '（D-362）。\nR2158-A 把 R2137-B 的 A/B 槽集精确化为三项分解 $[x^\\mu]\\Delta=|A\\setminus(A_2\\cup B_1)|-|B_3|$（转置双射 $B_2\\to A_2$、恒等吸收 $B_1$），但 A/B 桶级 Hall 在宽 $2$ 下失败（$C_5/C_6/C_7/W_4/K_{3,3}$／三棱柱 $=1/5/16/7/42/85$ 桶），而五格族全过，故 $T_{\\rm c}$ 的注入证书仍只走五格族。\n', 1)

assert '\r' not in s and '\t' not in s
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
n1 = len(s.encode('utf-8'))
l1 = s.count('\n')
print('bytes %d->%d (%+d), lines %d->%d (%+d)' % (n0, n1, n1 - n0, l0, l1, l1 - l0))
print('pipes', s.count('|'), 'dollars even?', s.count('$') % 2 == 0)
